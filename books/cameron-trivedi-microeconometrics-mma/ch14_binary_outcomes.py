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
# # Chapter 14 — Binary Outcome Models
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 14.2 (`mma14p1binary.do`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata reference
# run [`stata/ch14.do`](stata/ch14.do). The maximum score estimator of
# Section 14.7 (`mma14p2maxscore.lim`) is a LIMDEP program and is not
# repeated.
#
# Herriges and Kling's recreational fishing data: the choice between fishing
# from a pier and from a charter boat, explained by the log of the relative
# price.
#
# Original code for this chapter:
# [`mma14p1binary.do`](original/mma14p1binary.do) and
# [`mma14p2maxscore.lim`](original/mma14p2maxscore.lim)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read
from mmafit import Fit, mg, scalars

FISH = ("mode price crate dbeach dpier dprivate dcharter pbeach ppier pprivate pcharter "
        "qbeach qpier qprivate qcharter income").split()
fish = read("Nldata.asc", names=FISH)
d = fish[fish["mode"].isin([2, 4])].reset_index(drop=True)
d["charter"] = (d["mode"] == 4).astype(float)
d["lnrelp"] = np.log(d.pcharter / d.ppier)
print(d[["charter", "pcharter", "ppier", "lnrelp"]].describe().T)

# %% [markdown]
# ## Table 14.2 — logit, probit and OLS, default and robust standard errors

# %%
ex14_2_logit = sp.logit("charter ~ lnrelp", data=d)
ex14_2_logit_ll = ex14_2_logit.model_info["ll"]
ex14_2_probit = sp.probit("charter ~ lnrelp", data=d)
ex14_2_probit_ll = ex14_2_probit.model_info["ll"]
ex14_2_ols = sp.regress("charter ~ lnrelp", data=d)
ex14_2_logit_robust = sp.logit("charter ~ lnrelp", data=d, robust="robust")
ex14_2_probit_robust = sp.probit("charter ~ lnrelp", data=d, robust="robust")
ex14_2_ols_robust = sp.regress("charter ~ lnrelp", data=d, robust="hc1")
print(pd.DataFrame({k: [m.params["lnrelp"], m.std_errors["lnrelp"]] for k, m in [
    ("logit", ex14_2_logit), ("probit", ex14_2_probit), ("OLS", ex14_2_ols),
    ("logit robust", ex14_2_logit_robust), ("probit robust", ex14_2_probit_robust),
    ("OLS robust", ex14_2_ols_robust)]}, index=["slope", "se"]).round(4))
print("log likelihood: logit", round(ex14_2_logit_ll, 3), " probit", round(ex14_2_probit_ll, 3))

# %%
pred = pd.DataFrame({"plogit": np.asarray(ex14_2_logit.predict(d)),
                     "pprobit": np.asarray(ex14_2_probit.predict(d)),
                     "pols": np.asarray(ex14_2_ols.predict(d))})
for v in pred:
    globals()[f"sec14_2_pred_{v}"] = scalars(mean=pred[v].mean(), sd=pred[v].std(ddof=1), min=pred[v].min(),
                                             max=pred[v].max())
print(pred.describe().T.round(4))
ax = d.assign(**pred).sort_values("lnrelp").plot(x="lnrelp", y=["plogit", "pprobit", "pols"],
                                                 title="Predicted probability of charter")

# %% [markdown]
# ## Marginal effects: averaged over the sample and at the mean
#
# Stata: `margins, dydx(lnrelp)` and `margins, dydx(lnrelp) atmeans`.

# %%
sec14_2_logit_ame = mg(sp.margins(ex14_2_logit, d, variables=["lnrelp"], method="ame"))
sec14_2_logit_mem = mg(sp.margins(ex14_2_logit, d, variables=["lnrelp"], method="mem"))
sec14_2_probit_ame = mg(sp.margins(ex14_2_probit, d, variables=["lnrelp"], method="ame"))
sec14_2_probit_mem = mg(sp.margins(ex14_2_probit, d, variables=["lnrelp"], method="mem"))
for k in ["sec14_2_logit_ame", "sec14_2_logit_mem", "sec14_2_probit_ame", "sec14_2_probit_mem"]:
    print(k, globals()[k].params.iloc[0].round(4), globals()[k].std_errors.iloc[0].round(4))
