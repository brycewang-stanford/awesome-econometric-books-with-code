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
# # Chapter 21 — Regression and Matching with Observational Data
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 21, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case study *Founder/family ownership and quality of management* (World
# Management Survey, manufacturing firms with 50–5000 employees). The
# authors' code: [`ch21-wms.do`](original/ch21-ownership-management-quality/ch21-wms.do).
# Stata reference: [`stata/ch21.do`](stata/ch21.do).
#
# Regressions with confounders (and fully interacted), exact matching on
# cells of the confounders, and propensity-score matching
# (`psmatch2 ..., ate logit`, which is `sp.psmatch2(..., ate=True)`).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bkfit import bystats, counts, cut_at, cut_group, fvdesign, scalars, stats

# %% [markdown]
# ## Data

# %%
wms = read("wms_da_textbook-xsec.dta")
fam = ["Family owned, external CEO", "Family owned, family CEO", "Family owned, CEO unknown",
       "Founder owned, external CEO", "Founder owned, CEO unknown", "Founder owned, founder CEO"]
wms["foundfam_owned"] = wms["ownership"].isin(fam).astype(int)
for v in ("degree_nm", "degree_m"):
    wms[v] = wms[v].where(~(wms[v] < 0)) / 100
wms["degree_nm_bins"] = cut_at(wms["degree_nm"], [0, 0.001, 0.05, 0.20, 1.01])
wms["lnemp"] = np.log(wms["emp_firm"])
# encode competition_string (alphabetical, leading blanks first), then recode 1=2
levels = sorted(wms.loc[wms["competition"] != "", "competition"].unique())
wms["competition_n"] = wms["competition"].map({v: i for i, v in enumerate(levels, 1)}).replace(1, 2)
wms["compet_weak"] = (wms["competition_n"] == 2).astype(int)
wms["compet_moder"] = (wms["competition_n"] == 3).astype(int)
wms["compet_strong"] = (wms["competition_n"] == 4).astype(int)
wms["industry"] = wms["sic"]
wms["countrycode"] = wms["cty"].map({v: i for i, v in enumerate(sorted(wms["cty"].unique()), 1)})
wms = wms[~wms["ownership"].isin(["", "Government", "Other"]) & (wms["competition"] != "")]
wms = wms.dropna(subset=["management", "foundfam_owned", "degree_nm", "compet_moder", "compet_strong",
                         "industry", "countrycode", "lnemp"])
# drop if emp_firm<50; drop if emp_firm>5000
wms = wms[(wms["emp_firm"] >= 50) & (wms["emp_firm"] <= 5000)].copy()
wms["degree_nm_sq"] = wms["degree_nm"] ** 2
wms["age_young"] = (wms["firmage"] < 30).astype(int)
wms["age_old"] = ((wms["firmage"] > 80) & wms["firmage"].notna()).astype(int)
wms["age_unknown"] = wms["firmage"].isna().astype(int)
ex21_1_owned = bystats(wms, "management", "foundfam_owned", "N", "mean", "sd")
ex21_1_bins = counts(wms["degree_nm_bins"])
ex21_1_summ = scalars(**{f"{s}_{v}": stats(wms[v], s).params[s]
                         for v in ("management", "foundfam_owned", "degree_nm", "compet_moder", "compet_strong",
                                   "age_young", "age_old", "age_unknown", "lnemp")
                         for s in ("N", "mean", "sd")})
print(len(wms), "firms;", wms.groupby("foundfam_owned")["management"].mean().round(3).to_dict())

# %% [markdown]
# ## Regressions

# %%
conf = ["i.industry", "i.countrycode", "degree_nm", "degree_nm_sq", "compet_moder", "compet_strong",
        "age_young", "age_old", "age_unknown", "lnemp"]
inter = ["i.industry##i.countrycode"] + [f"i.industry##{v}" for v in (
    "c.degree_nm", "c.degree_nm_sq", "i.compet_moder", "i.compet_strong", "i.age_young", "i.age_old",
    "i.age_unknown", "c.lnemp")] + [f"i.countrycode##{v}" for v in (
    "c.degree_nm", "c.degree_nm_sq", "i.compet_moder", "i.compet_strong", "i.age_young", "i.age_old",
    "i.age_unknown", "c.lnemp")]


def ols(terms, rescale=False):
    X = fvdesign(wms, ["foundfam_owned"] + terms)
    if rescale:
        # sp.regress (1.47) checks every 0/1 regressor against the product of
        # every pair of other 0/1 regressors (a "did = treat * post" guardrail):
        # cubic in the number of dummies, hours for the ~800 columns here.
        # Doubling the control columns makes them non-binary; it halves their
        # own coefficients and leaves foundfam_owned's coefficient and
        # standard error unchanged (only those two are reported).
        X.iloc[:, 1:] = X.iloc[:, 1:] * 2.0
    return sp.regress("management ~ " + " + ".join(X.columns), data=pd.concat([wms[["management"]], X], axis=1),
                      robust="hc1")


ex21_2_simple = sp.regress("management ~ foundfam_owned", data=wms, robust="hc1")
ex21_2_conf = ols(conf)
r = ols(inter, rescale=True)
ex21_2_inter = scalars(b=r.params["foundfam_owned"], se=r.std_errors["foundfam_owned"])
print({"no confounders": ex21_2_simple.params["foundfam_owned"], "with confounders": ex21_2_conf.params["foundfam_owned"],
       "interacted": r.params["foundfam_owned"]})

# %% [markdown]
# ## Exact matching on cells of the confounders
#
# Cells: degree bins × age categories × competition × employment quintiles
# × industry × country. The effect is the average within-cell difference,
# weighted by all firms (ATE) or by the founder/family firms (ATET), in the
# cells that have both kinds.

# %%
wms["empbin5"] = cut_group(wms["emp_firm"], 5)
wms["age_mid"] = ((wms["age_young"] == 0) & (wms["age_old"] == 0) & (wms["age_unknown"] == 0)).astype(int)
wms["agecat"] = wms["age_young"] + 2 * wms["age_mid"] + 3 * wms["age_old"] + 4 * wms["age_unknown"]
ex21_3_empbins = bystats(wms, "emp_firm", "empbin5", "min", "max", "N")
cells = ["degree_nm_bins", "agecat", "competition_n", "empbin5", "industry", "countrycode"]
g = wms.groupby(cells)
cell = pd.DataFrame({"n": g.size(), "n1": g["foundfam_owned"].sum()})
cell["n0"] = cell["n"] - cell["n1"]
cell["y0"] = wms[wms.foundfam_owned == 0].groupby(cells)["management"].mean()
cell["y1"] = wms[wms.foundfam_owned == 1].groupby(cells)["management"].mean()
cell["d"] = cell["y1"] - cell["y0"]
both = cell.dropna(subset=["d"])
ex21_3_exact = scalars(cells=len(cell), n_both=cell.loc[(cell.n0 >= 1) & (cell.n1 >= 1), "n"].sum(),
                       n_one=cell.loc[(cell.n0 == 0) | (cell.n1 == 0), "n"].sum(),
                       ate=np.average(both["d"], weights=both["n"]), atet=np.average(both["d"], weights=both["n1"]))
print(pd.Series(ex21_3_exact.params).round(4))

# %% [markdown]
# ## Propensity-score matching

# %%
def psm(terms):
    X = fvdesign(wms, terms)
    X.columns = [f"x{j}" for j in range(X.shape[1])]
    df = pd.concat([wms[["foundfam_owned", "management"]].reset_index(drop=True), X.reset_index(drop=True)], axis=1)
    return sp.psmatch2(df, treat="foundfam_owned", covariates=list(X.columns), outcome="management", ate=True)


m1 = psm(conf)
info = m1.result.model_info
ex21_4_psm = scalars(att=m1.att, atu=info["atu"], ate=info["ate"], se_att=m1.se)
print(pd.Series(ex21_4_psm.params).round(5))

PARITY_NOTES = {}
