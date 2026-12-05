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
# # Chapter 17 — Panel Data
#
# Hansen, *Econometrics*, Chapter 17: firm investment (Hall and Hall's data,
# Invest1993), Tables 17.2 and 17.3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch17.do`](stata/ch17.do) runs the author's `chapter17.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Year-dummy
# coefficients are not compared, and the listing of Table 17.1 is left out.
#
# Original code for this chapter: [`chapter17.do`](original/chapter17.do) and
# the figure programs [`figure17_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import inspect
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data
from hfit import Fit

# weak-instrument, collinearity and data-type notices repeat many times
warnings.filterwarnings("ignore")

inv = read_data("Invest1993").sort_values(["cusip", "year"]).reset_index(drop=True)
for v in ["vala", "debta", "cfa"]:
    inv[f"L{v}"] = sp.lag(inv, v, 1, id="cusip", time="year")
x = ["Lvala", "Ldebta", "Lcfa"]
est = inv.dropna(subset=["inva"] + x)


def keep(res, terms):
    names = [next(c for c in ("Intercept", "const", "_cons") if c in res.params.index) if t == "_cons" else t
             for t in terms]
    return Fit(pd.Series(res.params[names].to_numpy(), index=terms),
               pd.Series(res.std_errors[names].to_numpy(), index=terms), nobs=int(res.nobs))


# %% [markdown]
# ## Table 17.2 — Pooled, random and fixed effects
#
# ```stata
# reg   inva L.vala L.debta L.cfa nyseamex i.ardsic, cluster(cusip)
# xtreg inva L.vala L.debta L.cfa nyseamex i.ardsic, vce(robust)
# xtreg inva L.vala L.debta L.cfa, fe vce(robust)
# xtreg inva L.vala L.debta L.cfa i.year, fe vce(robust)
# ```

# %%
f = "inva ~ Lvala + Ldebta + Lcfa + nyseamex + C(ardsic)"
pooled = sp.regress(f, data=est, cluster="cusip")
sec17_8_pooled = keep(pooled, x + ["nyseamex", "_cons"])
re = sp.panel(est, f, entity="cusip", time="year", method="re", cluster="cusip")
sec17_19_re = keep(re, x + ["nyseamex", "_cons"])
fe = sp.panel(est, "inva ~ Lvala + Ldebta + Lcfa", entity="cusip", time="year", method="fe", cluster="cusip")
sec17_19_fe = keep(fe, x)
fe2 = sp.panel(est, "inva ~ Lvala + Ldebta + Lcfa + C(year)", entity="cusip", time="year", method="fe",
               cluster="cusip")
sec17_19_fe2 = keep(fe2, x)
print(pd.DataFrame({"pooled": sec17_8_pooled.params, "RE": sec17_19_re.params,
                    "FE": sec17_19_fe.params, "FE+year": sec17_19_fe2.params}).round(5))

# %% [markdown]
# ### Hausman–Taylor
#
# ```stata
# xthtaylor inva L.vala L.debta L.cfa nyseamex i.ardsic i.year, ///
#     endog(L.vala L.debta nyseamex) vce(robust)
# ```

# %%
ht = sp.xthtaylor("inva ~ Lvala + Ldebta + Lcfa + nyseamex + C(ardsic) + C(year)", data=est, id="cusip",
                  endog=["Lvala", "Ldebta", "nyseamex"], vce="robust")
sec17_19_ht = keep(ht, x + ["nyseamex"])
print(sec17_19_ht.params)

# %% [markdown]
# ## Table 17.3 — System GMM
#
# `xtdpd` with `dgmmiv(..., lag(2 6))`, `lgmmiv()` and `iv(i.year)` is
# `sp.xtabond(method="system")` with time dummies, Stata's one-step weight
# (`h=2`) and the year dummies as instruments in both equations.
# ```stata
# xtdpd L(0/2).inva i.year, iv(i.year) dgmmiv(inva, lag(2 6)) lgmmiv(inva) twostep vce(robust)
# ```


# %%
def gmm_keep(r, names):
    d = r.detail.set_index("variable")
    ren = {"L1.inva": "L.inva", "L1.vala": "L.vala", "L1.debta": "L.debta", "L1.cfa": "L.cfa"}
    d.index = [ren.get(i, i) for i in d.index]
    return Fit(d.coefficient[names], d.se[names], nobs=int(r.model_info["n_obs"]))


kw = dict(id="cusip", time="year", lags=2, gmm_lags=(2, 6), method="system", twostep=True,
          time_dummies=True, constant=True, h=2, iv_equation="both")
# StatsPAI after 1.47.0 keeps the first level-period dummy by default, as
# xtabond2 does; time_dummy_rule="xtdpd" is the rule of Stata's xtdpd used here.
if "time_dummy_rule" in inspect.signature(sp.xtabond).parameters:
    kw["time_dummy_rule"] = "xtdpd"
g1 = sp.xtabond(inv, "inva", **kw)
sec17_41_gmm1 = gmm_keep(g1, ["L.inva", "L2.inva"])
g2 = sp.xtabond(inv, "inva", endogenous=["L(1/2).vala", "L(1/2).debta", "L(1/2).cfa"],
                endogenous_lags=(2, 6), **kw)
sec17_41_gmm2 = gmm_keep(g2, ["L.inva", "L2.inva", "L.vala", "L2.vala", "L.debta", "L2.debta", "L.cfa", "L2.cfa"])
print(g2.summary())
