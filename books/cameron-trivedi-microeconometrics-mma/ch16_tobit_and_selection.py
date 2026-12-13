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
# # Chapter 16 — Tobit and Selection Models
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Chapter 16 (`mma16p1tobit.do`, `mma16p2mills.do`,
# `mma16p3selection.do`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata reference
# run [`stata/ch16.do`](stata/ch16.do). `mma16p2mills.do` only plots the
# inverse Mills ratio. The book's CLAD estimates use the user-written
# `clad` command (bootstrap standard errors) and are not repeated.
#
# Original code for this chapter:
# [`mma16p1tobit.do`](original/mma16p1tobit.do),
# [`mma16p2mills.do`](original/mma16p2mills.do) and
# [`mma16p3selection.do`](original/mma16p3selection.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from mma_data import read
from mmafit import Fit, scalars

# %% [markdown]
# ## 16.2.1 — censored and truncated generated data
#
# $y^* = -2500 + 1000\ln w + \varepsilon$, $\varepsilon \sim N(0, 1000^2)$;
# $y$ is censored or truncated at 0.

# %%
g = read("mma16p1tobit.asc", names=["e", "lnwage", "ystar", "ytrunc", "ycens", "dy"])
sec16_2_ols_latent = sp.regress("ystar ~ lnwage", data=g, robust="hc1")
sec16_2_ols_censored = sp.regress("ycens ~ lnwage", data=g, robust="hc1")
sec16_2_ols_truncated = sp.regress("ytrunc ~ lnwage", data=g, robust="hc1")
# Stata: tobit ycens lnwage, ll(0)
sec16_2_tobit = sp.tobit(g, formula="ycens ~ lnwage", ll=0)
print(sec16_2_tobit.summary())
sec16_2_tobit_sigma = float(sec16_2_tobit.model_info.get("sigma", np.nan))
sec16_2_tobit_ll = float(sec16_2_tobit.model_info["log_likelihood"])
# Stata: truncreg ytrunc lnwage, ll(0)
sec16_2_truncreg = sp.truncreg(g[g.ytrunc.notna()], formula="ytrunc ~ lnwage", ll=0)
sec16_2_probit = sp.probit("dy ~ lnwage", data=g)

# Heckman's two-step estimator by hand, and with sp.heckman. The selection
# equation has the same regressor as the outcome equation, so the model is
# identified only by the nonlinearity of the inverse Mills ratio.
xb = sec16_2_probit.params["Intercept"] + sec16_2_probit.params["lnwage"] * g.lnwage
g["invmills"] = stats.norm.pdf(xb) / stats.norm.cdf(xb)
sec16_2_heckit_byhand = sp.regress("ytrunc ~ lnwage + invmills", data=g)
sec16_2_heckit_byhand_robust = sp.regress("ytrunc ~ lnwage + invmills", data=g, robust="hc1")
hk = sp.heckman(g, y="ytrunc", x=["lnwage"], z=["lnwage"], method="twostep")
print(hk.summary())

# %%
sec16_2_heckman_twostep = hk          # outcome equation; mills:lambda is reported apart
sec16_2_heckman_twostep_lambda = hk.model_info["lambda_coef"]
sec16_2_heckman_twostep_rho = hk.model_info["rho"]
print("lambda", round(sec16_2_heckman_twostep_lambda, 2), "rho", round(sec16_2_heckman_twostep_rho, 4))

# %% [markdown]
# ## 16.6 — two-part and selection models for medical expenditure (RAND HIE)
#
# Year 2 of the RAND Health Insurance Experiment. `DMED` is any spending,
# `LNMED` the log of spending when positive.

# %%
r = read("randdata.dta")
r = r[(r.year == 2) & r.educdec.notna()].reset_index(drop=True)
r = r.rename(columns={"meddol": "MED", "binexp": "DMED", "lnmeddol": "LNMED", "linc": "LINC", "lfam": "LFAM",
                      "educdec": "EDUCDEC", "xage": "AGE", "female": "FEMALE", "child": "CHILD",
                      "fchild": "FEMCHILD", "black": "BLACK", "disea": "NDISEASE", "physlm": "PHYSLIM",
                      "hlthg": "HLTHG", "hlthf": "HLTHF", "hlthp": "HLTHP", "idp": "IDP", "logc": "LC",
                      "lpi": "LPI", "fmde": "FMDE"})
XLIST = ["LC", "IDP", "LPI", "FMDE", "PHYSLIM", "NDISEASE", "HLTHG", "HLTHF", "HLTHP", "LINC", "LFAM",
         "EDUCDEC", "AGE", "FEMALE", "CHILD", "FEMCHILD", "BLACK"]
X = " + ".join(XLIST)
print(r[["MED", "DMED", "LNMED"]].describe().T)

# two-part model
ex16_6_twopart_probit = sp.probit(f"DMED ~ {X}", data=r)
ex16_6_twopart_probit_ll = ex16_6_twopart_probit.model_info["ll"]
ex16_6_twopart_ols = sp.regress(f"LNMED ~ {X}", data=r)
pos = r[r.LNMED.notna()]
resid = ex16_6_twopart_ols.residuals()
n_pos, k = len(resid), len(ex16_6_twopart_ols.params)
ex16_6_twopart_ols_ll = -n_pos / 2 * (np.log(2 * np.pi) + np.log(np.sum(resid ** 2) / n_pos) + 1)
# Stata's `estat hettest` default: the Breusch-Pagan score statistic on the
# fitted values (normal errors); sp.estat's default is Koenker's N R2 on all
# regressors, so both options are set
sec16_6_hettest = sp.estat(ex16_6_twopart_ols, "hettest", print_results=False, variables="fitted",
                           version="normal")["statistic"]
s = np.sqrt(np.sum(resid ** 2) / (n_pos - k))
pmed = np.asarray(ex16_6_twopart_probit.predict(r)) * np.exp(np.asarray(ex16_6_twopart_ols.predict(r)) + s ** 2 / 2)
sec16_6_twopart_pred = scalars(mean=pmed.mean(), sd=pmed.std(ddof=1))
print("two-part model: mean predicted expenditure", round(pmed.mean(), 2), "actual", round(r.MED.mean(), 2))

# %%
# sample selection model, ML and two-step (all regressors in both equations)
hml = sp.heckman(r, y="LNMED", x=XLIST, select="DMED", z=XLIST, method="ml")
print(hml.summary())


def pick(res, terms, n):
    return Fit(res.params[terms], res.std_errors[terms], n)


n_all = len(r)
ex16_6_heckman_ml = pick(hml, XLIST + ["Intercept"], n_all)
ex16_6_heckman_ml_select = pick(hml, [f"select:{v}" for v in XLIST] + ["select:Intercept"], n_all)
ex16_6_heckman_ml_select.params.index = ex16_6_heckman_ml_select.std_errors.index = XLIST + ["Intercept"]
ex16_6_heckman_ml_aux = scalars(rho_hat=hml.params["rho"], sigma_hat=hml.params["sigma"], lambda_hat=hml.params["lambda"],
                                ll=hml.model_info.get("log_likelihood", hml.model_info.get("ll", np.nan)))
h2s = sp.heckman(r, y="LNMED", x=XLIST, select="DMED", z=XLIST, method="twostep")
ex16_6_heckman_twostep = h2s
ex16_6_heckman_twostep_aux = scalars(rho_hat=h2s.model_info["rho"], sigma_hat=h2s.model_info["sigma"],
                                     lambda_hat=h2s.model_info["lambda_coef"])
print(pd.DataFrame({"ML": ex16_6_heckman_ml_aux.params.iloc[:3].values,
                    "two-step": ex16_6_heckman_twostep_aux.params.values}, index=["rho", "sigma", "lambda"]).round(4))
