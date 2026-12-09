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
# # Chapter 18 — Difference in Differences
#
# Hansen, *Econometrics*, Chapter 18: the New Jersey minimum wage (Card and
# Krueger 1994), police and car theft in Buenos Aires (Di Tella and
# Schargrodsky 2004), and Sunday liquor sales (Bernheim, Meer and Novarro
# 2016), with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch18.do`](stata/ch18.do) runs the author's `chapter18.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `xtreg, fe vce(robust)` clusters on the panel unit:
# `sp.panel(method="fe", cluster=unit)`.
#
# Original code for this chapter: [`chapter18.do`](original/chapter18.do) and
# the figure programs [`figure18_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data
from hfit import Fit

# weak-instrument, collinearity and data-type notices repeat many times
warnings.filterwarnings("ignore")

ck = read_data("CK1994")
ck["fte"] = ck.empft + ck.emppt / 2 + ck.nmgrs
ck = ck[ck.fte.notna()]
ck = ck[ck.groupby("store").fte.transform("size") == 2].copy()


def keep(res, terms):
    return Fit(pd.Series(res.params[terms].to_numpy(), index=terms),
               pd.Series(res.std_errors[terms].to_numpy(), index=terms), nobs=int(res.nobs))


def fe(data, rhs, unit, terms, cluster=True):
    r = sp.panel(data, f"{data.attrs['y']} ~ {rhs}", entity=unit, time=data.attrs["t"], method="fe",
                 **({"cluster": unit} if cluster else {}))
    return r, keep(r, terms)


# %% [markdown]
# ## Card and Krueger (1994)

# %%
for s in (1, 0):
    for t in (0, 1):
        globals()[f"sec18_2_mean_s{s}t{t}"] = float(ck[(ck.state == s) & (ck.time == t)].fte.mean())
ck["treatment"] = ck.time * ck.state
sec18_3_did = sp.regress("fte ~ state + time + treatment", data=ck, cluster="store")
print(sec18_3_did.summary())
# xtreg needs no time variable; sp.panel needs one with unique entity-period
# pairs, which the state fixed effects (many stores per state and period) do not
# have, so the row number is the "time". (StatsPAI 1.47.0 also stopped when the
# time column was a regressor; 1.48.0 accepts it.)
ck["row"] = np.arange(len(ck))
ck.attrs.update(y="fte", t="row")
sec18_4_fe_state = keep(sp.panel(ck, "fte ~ treatment + time", entity="state", time="row", method="fe"),
                        ["treatment", "time"])
_, sec18_4_fe_store = fe(ck, "treatment + time", "store", ["treatment", "time"])
_, sec18_6_hours = fe(ck, "treatment + time + hoursopen", "store", ["treatment", "time", "hoursopen"])
for r in ["southj", "centralj", "northj", "pa1", "pa2"]:
    for t in (0, 1):
        globals()[f"sec18_7_mean_{r}_t{t}"] = float(ck[(ck[r] == 1) & (ck.time == t)].fte.mean())
for v in ["southj", "northj", "pa1"]:
    ck[f"treat_{v}"] = ck.time * ck[v]
ck.attrs.update(y="fte", t="row")
m, sec18_7_regions = fe(ck, "treatment + time + treat_southj + treat_northj", "store",
                        ["treatment", "time", "treat_southj", "treat_northj"])
sec18_7_regions_F = sp.test(m, ["treat_southj = 0", "treat_northj = 0"])["statistic"]
m, sec18_7_pa = fe(ck, "treatment + time + treat_pa1", "store", ["treatment", "time", "treat_pa1"])
sec18_7_pa_F = sp.test(m, "treat_pa1 = 0")["statistic"]

# %% [markdown]
# ## Di Tella and Schargrodsky (2004)

# %%
ds = read_data("DS2004")
ds = ds[ds.month != 7].copy()
ds["after"] = (ds.month > 7).astype(float)
ds["treatment"] = ds.sameblock * ds.after
for a in (0, 1):
    for b in (1, 0):
        globals()[f"sec18_8_mean_a{a}b{b}"] = float(ds[(ds.after == a) & (ds.sameblock == b)].thefts.mean())
ds.attrs.update(y="thefts", t="month")
_, sec18_8_fe = fe(ds, "treatment + C(month)", "block", ["treatment"])
for mo in [4, 5, 6, 8, 9, 10, 11, 12]:
    for b in (1, 0):
        globals()[f"sec18_8_month{mo}_b{b}"] = float(ds[(ds.month == mo) & (ds.sameblock == b)].thefts.mean())
for mo in [4, 8, 9, 10, 11]:
    ds[f"treatment{mo}"] = ds.sameblock * (ds.month == mo)
ds.attrs.update(y="thefts", t="month")
dyn = ["treatment", "treatment8", "treatment9", "treatment10", "treatment11"]
m, sec18_9_dynamic = fe(ds, " + ".join(dyn) + " + C(month)", "block", dyn)
sec18_9_dynamic_F = sp.test(m, [f"{v} = 0" for v in dyn[1:]])["statistic"]
m, sec18_10_pretrend = fe(ds, "treatment + treatment4 + C(month)", "block", ["treatment", "treatment4"])
sec18_10_pretrend_F = sp.test(m, "treatment4 = 0")["statistic"]

# %% [markdown]
# ## Bernheim, Meer and Novarro (2016): state trends

# %%
bmn = read_data("BMN2016")
xv = ["liqonsun", "liqoffsun", "unempw", "liqOnOutflows", "liqOffOutflows"]
bmn.attrs.update(y="logliq", t="year")
m, sec18_12_bmn = fe(bmn, "C(year) + " + " + ".join(xv), "id", xv)
yr = [t for t in m.params.index if t.startswith(("C(year)", "year["))]
sec18_12_bmn_F = sp.test(m, [f"{t} = 0" for t in yr])["statistic"]
print(m.summary())

# state-specific linear trends: one trend is redundant given the year dummies
bmn["t"] = bmn.year - bmn.year.min()
ids = sorted(bmn.id.unique())
for i in ids[1:]:
    bmn[f"trend{int(i)}"] = (bmn.id == i) * bmn.t
trends = " + ".join(f"trend{int(i)}" for i in ids[1:])
bmn.attrs.update(y="logliq", t="year")
_, sec18_13_trends = fe(bmn, "C(year) + " + trends + " + " + " + ".join(xv), "id", xv)
print(sec18_13_trends.params)
