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
# # Module T — Difference in differences: the minimum wage
#
# Chernozhukov et al., *Applied Causal Inference Powered by ML and AI*,
# notebook `T-3_Diff-in-Diff_Minimum_Wage_Example.ipynb` (book Chapter 16)
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Counties of states that raised the minimum wage in 2004 against counties of
# states that had not (yet) raised it; outcome: log teen employment, in
# changes from 2003; controls: the 2001 levels of employment, population and
# average pay, and the census region. Doubly robust ATT with cross-fitting
# (Sant'Anna–Zhao), five stratified folds (`StratifiedKFold(5, shuffle=True,
# random_state=1234)`, labels saved for Stata), propensities clipped to
# [0.01, 0.99]. 2002 is a placebo (pre-treatment) year.
#
# **Learners compared**: no controls (means), "basic" (least squares and a
# logit on the controls) and "expansion" (the same on regions interacted
# with the three 2001 levels). The notebook's logit is scikit-learn's
# default `LogisticRegression` (an L2 penalty with C = 1); the compared logit
# is unpenalised, as Stata's `logit`, and the notebook's version is shown.
# Lasso / ridge (CV), random forests, the "best" and the stacked learners
# are not compared.
#
# Stata reference: [`stata/ch12.do`](stata/ch12.do); run this script first.
#
# Original code for this chapter:
# [`T-3 Diff-in-Diff Minimum Wage Example.ipynb`](original/T/T-3%20Diff-in-Diff%20Minimum%20Wage%20Example.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression, LogisticRegression
from sklearn.model_selection import StratifiedKFold
from cml_data import read, save
from cmfit import Logit, est

data = read("minwage_data.csv")
data = data.drop(columns=[c for c in data.columns if c.startswith("Unnamed")])
data = data.loc[(data.G == 0) | (data.G > 2001)]
data = data.drop(columns=["countyreal", "state_name", "FIPS", "emp0A01_BS", "quarter", "censusdiv", "pop",
                          "annual_avg_pay", "state_mw", "fed_mw", "ever_treated"])
years = [2001, 2002, 2003, 2004, 2005, 2006, 2007]
treat, cont = {}, {}
for year in years:
    treat[year] = data.loc[(data.G == 2004) & (data.year == year)].copy()
    cont[year] = data.loc[((data.G == 0) | (data.G > year)) & (data.year == year)].copy()
for t in (treat, cont):
    t[2001] = t[2001].drop(columns=["year", "G", "region", "treated"])
treatB = pd.merge(treat[2003], treat[2001], on="id", suffixes=["_pre", "_0"]).drop(
    columns=["treated", "lpop_pre", "lavg_pay_pre", "year", "G"])
contB = pd.merge(cont[2003], cont[2001], on="id", suffixes=["_pre", "_0"]).drop(
    columns=["treated", "lpop_pre", "lavg_pay_pre", "year", "G"])
did_data = {}
for year in [2002, 2004, 2005, 2006, 2007]:
    tt = treat[year].drop(columns=["lpop", "lavg_pay", "year", "G", "region"])
    cc = cont[year].drop(columns=["lpop", "lavg_pay", "year", "G", "region"])
    td = pd.merge(tt, treatB, on="id")
    td["dy"] = td["lemp"] - td["lemp_pre"]
    td = td.drop(columns=["id", "lemp", "lemp_pre"])
    td["treated"] = 1
    cd = pd.merge(cc, contB, on="id")
    cd["dy"] = cd["lemp"] - cd["lemp_pre"]
    cd = cd.drop(columns=["id", "lemp", "lemp_pre"])
    dd = pd.concat((td, cd))
    dummies = pd.get_dummies(dd.region, drop_first=True, prefix="region", dtype=float)
    did_data[year] = pd.concat((dd, dummies), axis=1).drop(columns=["region"]).reset_index(drop=True)
did_data[2004].head()


# %% [markdown]
# The notebook's estimator: outcome change regressed on X among the
# controls, propensity of treatment, and the share treated in the training
# folds (`phat`), combined in the ATT score.

# %%
def final_stage(D, y, Dhat, yhat, phat):
    phihat = ((D - Dhat) / (phat * (1 - Dhat))) * (y - yhat)
    point = np.mean(phihat) / np.mean(D / phat)
    phihat = (phihat - point * (D / phat)) / np.mean(D / phat)
    return point, np.sqrt(np.mean(phihat ** 2) / len(D))


def expansion(X, regions):
    """Regions times (1, lemp_0, lpop_0, lavg_pay_0): the notebook's formula."""
    base = X[["lemp_0", "lpop_0", "lavg_pay_0"]]
    cols = [X[r].rename(r) for r in regions] + [base[c] for c in base]
    cols += [(X[r] * base[c]).rename(f"{r}_{c}") for r in regions for c in base]
    return pd.concat(cols, axis=1)


def dr_att(X, D, y, folds, kind, logit=Logit):
    yhat, Dhat, phat = np.zeros(len(y)), np.zeros(len(y)), np.zeros(len(y))
    for k in np.unique(folds):
        tr, te = folds != k, folds == k
        phat[te] = D[tr].mean()
        if kind == "none":
            yhat[te] = y[tr & (D == 0)].mean()
            Dhat[te] = D[tr].mean()
        else:
            yhat[te] = LinearRegression().fit(X[tr & (D == 0)], y[tr & (D == 0)]).predict(X[te])
            Dhat[te] = logit().fit(X[tr], D[tr]).predict_proba(X[te])[:, 1]
    Dhat = np.clip(Dhat, 0.01, 0.99)
    point, se = final_stage(D, y, Dhat, yhat, phat)
    return est(point, se, rmse_y=np.sqrt(np.mean((y - yhat)[D == 0] ** 2)), rmse_d=np.sqrt(np.mean((D - Dhat) ** 2)))


def sklearn_logit():
    return LogisticRegression(random_state=123)


table, shown = {}, {}
for year in [2002, 2004, 2005, 2006, 2007]:
    dd = did_data[year]
    regions = [c for c in dd.columns if c.startswith("region_")]
    X = dd.drop(columns=["treated", "dy"])
    D = dd["treated"].to_numpy()
    y = dd["dy"].to_numpy()
    folds = np.zeros(len(y), dtype=int)
    for j, (_, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=1234).split(X, D)):
        folds[te] = j + 1
    Xe = expansion(X, regions)
    out = pd.concat([dd[["dy", "treated"]], X[["lemp_0", "lpop_0", "lavg_pay_0"] + regions]
                     .set_axis([f"x{j}" for j in range(1, 4 + len(regions))], axis=1),
                     Xe.set_axis([f"e{j}" for j in range(1, Xe.shape[1] + 1)], axis=1)], axis=1)
    out["fold"] = folds
    save(out, f"ch12_did_{year}")
    Xb = X[["lemp_0", "lpop_0", "lavg_pay_0"] + regions].to_numpy(float)
    for kind, Xm in [("none", Xb), ("basic", Xb), ("expansion", Xe.to_numpy(float))]:
        r = dr_att(Xm, D, y, folds, kind)
        globals()[f"sec12_{year}_{kind}"] = r
        table[(year, kind)] = r.params["b"], r.std_errors["b"]
        if kind != "none":
            s = dr_att(Xm, D, y, folds, kind, logit=sklearn_logit)
            shown[(year, kind)] = s.params["b"], s.std_errors["b"]
pd.DataFrame(table, index=["att", "se"]).T.round(4)

# %% [markdown]
# With the notebook's L2-penalised logit (shown, not compared):

# %%
pd.DataFrame(shown, index=["att", "se"]).T.round(4)
