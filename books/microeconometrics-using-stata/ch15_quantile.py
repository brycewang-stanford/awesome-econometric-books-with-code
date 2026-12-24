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
# # Chapter 15 — Quantile Regression
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 15,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch15.do`](stata/ch15.do) runs the authors'
# `mus215quantile.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
# Medical expenditures of the elderly (MEPS).
#
# `sp.qreg` has Stata's `qreg` standard errors (`vce="iid"` and
# `vce="robust"`) and those of Santos Silva's `qreg2` (`vce="kernel"`, or
# `"cluster"`). Left out: bootstrap standard errors (`bsqreg`, `sqreg`) and
# the graphs (`qplot`, `grqreg`).
#
# Original code for this chapter:
# [`mus215quantile.do`](original/mus215quantile.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data, sim_csv
from musfit import Fit, summ

meps = read_data("mus203mepsmedexp").dropna(subset=["ltotexp"])
xv = ["suppins", "totchr", "age", "female", "white"]
X = " + ".join(xv)
f = f"ltotexp ~ {X}"


def qfit(r):
    """sp.qreg results in Stata's order (constant last)."""
    d = r.detail.set_index("variable")
    d.index = ["_cons" if i in ("const", "Intercept", "_cons") else i for i in d.index]
    order = [i for i in d.index if i != "_cons"] + ["_cons"]
    return Fit(d.coefficient[order], d.se[order], nobs=int(r.model_info["n_obs"]))


sec15_2_summ = summ(meps, ["ltotexp"] + xv)
sec15_2_centile = float(np.ravel(sp.sample_quantile(meps.ltotexp, 0.25, type=6))[0])    # Stata's centile is type 6
sec15_2_q25_cons = qfit(sp.qreg(meps, "ltotexp ~ 1", quantile=0.25))           # qreg ltotexp, quantile(.25)
q25 = sp.qreg(meps, f, quantile=0.25)
sec15_2_q25 = qfit(q25)
b = sec15_2_q25.params
sec15_2_mult = float(np.exp(b["_cons"] + sum(b[v] * meps[v] for v in xv)).mean())
print(q25.detail)

# %% [markdown]
# ## 15.3 — OLS and quantile regressions at the quartiles

# %%
sec15_3_ols = sp.regress(f, data=meps, robust="hc1")
for q in (25, 50, 75):
    globals()[f"sec15_3_q{q}"] = qfit(sp.qreg(meps, f, quantile=q / 100, vce="robust"))
print(pd.DataFrame({"OLS": sec15_3_ols.params.rename({"Intercept": "_cons"}),
                    "q25": sec15_3_q25.params, "q50": sec15_3_q50.params, "q75": sec15_3_q75.params}).round(3))

# %% [markdown]
# ## 15.4 — Standard errors of the median regression
#
# ```stata
# qreg  ltotexp $x, quantile(.50)                   // iid errors
# qreg2 ltotexp $x, quantile(0.5)                   // heteroskedasticity-robust
# qreg2 ltotexp $x, quantile(.50) cluster(educyr)
# ```

# %%
sec15_4_iid = qfit(sp.qreg(meps, f, quantile=0.5))
sec15_4_qreg2 = qfit(sp.qreg(meps, f, quantile=0.5, vce="kernel"))
sec15_4_cluster = qfit(sp.qreg(meps, f, quantile=0.5, vce="cluster", cluster="educyr"))
lv = meps.dropna(subset=["totexp"])
sec15_4_levels_cluster = qfit(sp.qreg(lv, f"totexp ~ {X}", quantile=0.5, vce="cluster", cluster="educyr"))
# In levels the median regression has several solutions (both programs warn of it), so the
# check-function loss of the two solutions is compared too
b = sec15_4_levels_cluster.params
sec15_4_levels_loss = float(0.5 * (lv["totexp"] - b["_cons"] - lv[xv] @ b[xv]).abs().sum())
ols = sp.regress(f, data=meps)
sec15_4_hettest = sp.estat(ols, "hettest", variables=xv, version="iid", print_results=False)["statistic"]
sq = sp.sqreg(meps, "ltotexp", xv, quantiles=[0.25, 0.5, 0.75], reps=20, seed=10101)
for q in (25, 50, 75):
    for v in xv + ["_cons"]:
        globals()[f"sec15_4_sq_{q}_{v}"] = float(sq.params[f"q{q}:{'Intercept' if v == '_cons' else v}"])

# %% [markdown]
# ## 15.5 — Simulated heteroskedastic data
#
# y = 1 + x2 + x3 + (0.1 + 0.5 x2) e with x2 ~ χ²(1), N = 10,000
# (`mus_data.sim_csv`). The slope of x2 changes with the quantile, the
# slope of x3 does not.

# %%
s = pd.read_csv(sim_csv("ch15_het", 10000, {"x2": "chi2_1", "n3": "normal", "n4": "normal"}, 10112))
s["x3"] = 5 * s.n3
s["e"] = 5 * s.n4
s["u"] = (0.1 + 0.5 * s.x2) * s.e
s["y"] = 1 + s.x2 + s.x3 + s.u
sec15_5_summ = summ(s, ["e", "x2", "x3", "u", "y"])
sec15_5_ols = sp.regress("y ~ x2 + x3", data=s)
sec15_5_ols_rob = sp.regress("y ~ x2 + x3", data=s, robust="hc1")
for q in (25, 50, 75):
    globals()[f"sec15_5_q{q}"] = qfit(sp.qreg(s, "y ~ x2 + x3", quantile=q / 100))
print(pd.DataFrame({q: globals()[f"sec15_5_q{q}"].params for q in (25, 50, 75)}).round(3))

# %% [markdown]
# ## 15.6 — Quantile treatment effect of supplementary insurance

# %%
sec15_6_qte = qfit(sp.qreg(meps, "ltotexp ~ suppins", quantile=0.25, vce="robust"))
print(sec15_6_qte.params)

# %%
PARITY_OBJECTIVE = {"sec15_4_levels_cluster": "sec15_4_levels_loss"}
PARITY_NOTES = {
    "sec15_4_levels_cluster": "the median regression in levels has several solutions (both Stata and sp.qreg warn of it); the "
        "constant and white differ, and the standard errors follow the solution chosen, but the "
        "check-function loss is the same",
}
