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
# # Chapter 10 — Instrumental variables: does college make people vote?
#
# Murnane and Willett, *Methods Matter* (2011), Chapter 10, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Dee's High School
# and Beyond data: whether a young adult is registered to vote (`register`)
# against whether they attended college (`college`), with the distance from
# their high school to the nearest two-year college (`distance`) as the
# instrument. The chapter compares OLS, the Wald ratio, two-stage least
# squares, three-stage least squares and models in which the effect of college
# differs by race. The Stata reference run is [`stata/ch10.do`](stata/ch10.do).
#
# | Stata (UCLA page) | StatsPAI |
# |---|---|
# | `summarize x, detail`; `ttest x == 0` | `sp.sumstats` (`mwfit.detail`); `sp.ttest(d, "x", mu=0)` |
# | `tabulate register college, chi2` | `sp.tab(d, "register", "college", output="dataframe").attrs["test"]` |
# | `pwcorr ..., sig`; `correlate ..., covariance` | `sp.pwcorr(d, [...], output="dataframe")`; pandas `.cov()` |
# | `regress register college` | `sp.regress("register ~ college", d)` |
# | `ivreg register (college = distance), first` | `sp.ivreg("register ~ (college ~ distance)", d)`; first stage `sp.regress` |
# | `reg3 (register = college) (college = distance), corr(u)` | `sp.three_sls({"register": ("register", [], ["college"]), "college": ("college", ["distance"], [])}, d, instruments=["distance"])` |
#
# The page's `ivreg` is Stata 10's command, `ivregress 2sls ..., small` in
# Stata 18 and `sp.ivreg`'s default. `reg3` (and `sp.three_sls`) take every
# left-hand variable as endogenous and every other variable as an
# instrument. Some first-stage and 3SLS coefficients are zero in theory (the
# instrument interacted with one race in the equation of college interacted
# with another); both programs print rounding noise (1e-15) for them, so both
# sides write coefficients below 1e-10 as 0 before the comparison
# (`mwfit.zap`, `stata/pexz.ado`). Every number agrees with the page; in the
# third 3SLS system the page writes `hisp`, Stata's abbreviation of
# `hispanic`.
#
# **Not covered.** The expected frequencies and χ² contributions of the
# cross-tabulation (only the test is compared).
#
# Original code for this chapter: [`ch10.txt`](original/stata/ch10.txt)
# ([SAS version](original/sas/ch10.txt); [sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mwfit import detail, scalars, ttest_fit, zap
from mwm_data import read

d = read("ch10_dee")



# %% [markdown]
# ## Example 10.1 — The outcome, the treatment and the instrument
# Stata: `summarize register college, detail`; `ttest register == 0`; `ttest college == 0`;
# `summarize distance, detail`; `ttest distance == 0`

# %%
ex10_1_sum_register = scalars(**detail(d, "register"))
ex10_1_sum_college = scalars(**detail(d, "college"))
ex10_1_sum_distance = scalars(**detail(d, "distance"))
ex10_1_ttest_register = ttest_fit(sp.ttest(d, "register", mu=0))
ex10_1_ttest_college = ttest_fit(sp.ttest(d, "college", mu=0))
ex10_1_ttest_distance = ttest_fit(sp.ttest(d, "distance", mu=0))
print(d[["register", "college", "distance"]].describe().T)

# %% [markdown]
# ## Example 10.2 — Registration by college attendance
# Stata: `tabulate register college, chi2`

# %%
tab = sp.tab(d, "register", "college", output="dataframe")
print(tab)
ex10_2_tab = scalars(chi2=tab.attrs["test"]["chi2"], p=tab.attrs["test"]["pvalue"])

# %% [markdown]
# ## Example 10.3 — Correlations and covariances
# Stata: `pwcorr register college, sig`; `correlate register college, covariance`;
# the same with `distance`

# %%
v = ["register", "college", "distance"]
r = sp.pwcorr(d, v, output="dataframe", stars=False)
p = r.attrs["pvalues"]
ex10_3_corr = scalars(r=r.loc["college", "register"], p=p.loc["college", "register"])
ex10_3_corr3 = scalars(r21=r.loc["college", "register"], r31=r.loc["distance", "register"],
                       r32=r.loc["distance", "college"], p21=p.loc["college", "register"],
                       p31=p.loc["distance", "register"], p32=p.loc["distance", "college"])
cv = d[v].astype(float).cov()
print(r.round(4), cv.round(6), sep="\n\n")
ex10_3_cov = scalars(v11=cv.iloc[0, 0], c21=cv.iloc[1, 0], v22=cv.iloc[1, 1])
ex10_3_cov3 = scalars(v11=cv.iloc[0, 0], v21=cv.iloc[1, 0], v22=cv.iloc[1, 1],
                      v31=cv.iloc[2, 0], v32=cv.iloc[2, 1], v33=cv.iloc[2, 2])

# %% [markdown]
# ## Example 10.4 — OLS
# Stata: `regress register college`

# %%
ex10_4_ols = sp.regress("register ~ college", data=d)
print(ex10_4_ols.summary())

# %% [markdown]
# ## Example 10.5 — The Wald estimator and two-stage least squares
# Stata: `display -.136873/-.482472`; `ivreg register (college = distance), first`
#
# The ratio of the covariances of `register` and of `college` with the
# instrument is the IV estimate (0.284); the page divides the rounded
# covariances, this divides the exact ones, which is the ratio of the
# reduced-form slope to the first-stage slope.

# %%
rf = sp.regress("register ~ distance", data=d)
ex10_5_first = sp.regress("college ~ distance", data=d)
ex10_5_wald = rf.params["distance"] / ex10_5_first.params["distance"]
print("Wald estimate:", ex10_5_wald)
ex10_5_iv = sp.ivreg("register ~ (college ~ distance)", data=d)
print(ex10_5_iv.summary())

# %% [markdown]
# ## Example 10.6 — Three-stage least squares
# Stata: `reg3 (register = college) (college = distance), corr(u)`; `matrix list e(Sigma)`
#
# With one instrument both equations are exactly identified, so 3SLS gives
# the 2SLS estimates; the standard errors differ (no small-sample
# correction). The residual correlation is −0.115.

# %%
ex10_6_3sls = sp.three_sls({"register": ("register", [], ["college"]),
                            "college": ("college", ["distance"], [])},
                           data=d, instruments=["distance"])
print(ex10_6_3sls.summary())


def sigma(res):
    """reg3's e(Sigma), lower triangle row by row, and corr(register, college)."""
    S = np.asarray(res.sigma, float)
    out = {f"s{i + 1}_{j + 1}": S[i, j] for i in range(len(S)) for j in range(i + 1)}
    out["corr12"] = S[1, 0] / np.sqrt(S[0, 0] * S[1, 1])
    return scalars(**out)


ex10_6_sigma = sigma(ex10_6_3sls)
print(ex10_6_3sls.sigma)

# %% [markdown]
# ## Example 10.7 — 2SLS with race controls
# Stata: `ivreg register black hispanic otherrace (college = distance), first`

# %%
race = ["black", "hispanic", "otherrace"]
ex10_7_first = sp.regress("college ~ black + hispanic + otherrace + distance", data=d)
ex10_7_iv = sp.ivreg("register ~ (college ~ distance) + black + hispanic + otherrace", data=d)
print(ex10_7_iv.summary())

# %% [markdown]
# ## Example 10.8 — Does the effect of college differ by race? 2SLS with interactions
# Stata: `gen distxblack = distance*black` (and so on); `gen collegexblack = college*black` (and so on);
# `ivreg register black hispanic otherrace (college collegexblack collegexhispanic collegexotherrace = distance distxblack distxhispanic distxotherrace), first`

# %%
for r_ in race:
    d[f"distx{r_}"] = (d["distance"] * d[r_]).astype("float32").astype(float)
    d[f"collegex{r_}"] = (d["college"] * d[r_]).astype("float32").astype(float)
dx = [f"distx{r_}" for r_ in race]
cx = [f"collegex{r_}" for r_ in race]
zs = " + ".join(["black", "hispanic", "otherrace", "distance"] + dx)
for y in ["college"] + cx:
    globals()[f"ex10_8_first_{y}"] = zap(sp.regress(f"{y} ~ {zs}", data=d))
ex10_8_iv = sp.ivreg("register ~ (college + collegexblack + collegexhispanic + collegexotherrace"
                     " ~ distance + distxblack + distxhispanic + distxotherrace)"
                     " + black + hispanic + otherrace", data=d)
print(ex10_8_iv.summary())

# %% [markdown]
# ## Example 10.9 — The same model by 3SLS, with three sets of first-stage equations
# Stata: `reg3 (register = college collegexblack collegexhispanic collegexotherrace black hispanic otherrace) (college = ...) (collegexblack = ...) ..., corr(u)`
#
# (a) every instrument in every first-stage equation; (b) each interaction
# predicted only by its race dummy and its instrument interaction; (c) as (b)
# and `college` predicted without the instrument interactions.

# %%
allz = ["distance"] + race + dx
reg = {"register": ("register", race, ["college"] + cx)}
systems = {
    "a": dict(reg, college=("college", allz, []), **{c: (c, allz, []) for c in cx}),
    "b": dict(reg, college=("college", allz, []), **{c: (c, [r_, x], []) for c, r_, x in zip(cx, race, dx)}),
    "c": dict(reg, college=("college", ["distance"] + race, []),
              **{c: (c, [r_, x], []) for c, r_, x in zip(cx, race, dx)}),
}
for k, eqs in systems.items():
    res = sp.three_sls(eqs, data=d, instruments=allz)
    globals()[f"ex10_9_3sls_{k}"] = zap(res)
    globals()[f"ex10_9_sigma_{k}"] = sigma(res)
    # StatsPAI 1.48.0: params.filter(like=...) raises (see the 1.48.0 problem file)
    print(f"system ({k}):", res.params[res.params.index.str.startswith("register:")].round(4).to_dict())
