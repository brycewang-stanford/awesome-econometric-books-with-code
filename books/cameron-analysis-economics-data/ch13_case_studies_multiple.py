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
# # Chapter 13 — Case studies for multiple regression
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 13, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): school
# academic performance, a Cobb–Douglas production function, the Phillips
# curve and omitted-variable bias, automobile fuel efficiency, the RAND
# health insurance experiment, a difference-in-differences study of health
# clinics in South Africa, the incumbency advantage as a regression
# discontinuity, and institutions and growth by instrumental variables. The
# Stata reference run is [`stata/ch13.do`](stata/ch13.do).
#
# The book has no Stata do-file for this chapter. The examples follow the
# metricsAI notebook the book's site links to
# ([`ch13_Case_Studies_for_Multiple_Regression.ipynb`](original/metricsai/notebooks_colab/ch13_Case_Studies_for_Multiple_Regression.ipynb),
# which uses pyfixest), and the reference do-file was written for this port
# with the Stata command for each covariance choice:
#
# | Notebook (pyfixest) | Stata | StatsPAI |
# |---|---|---|
# | `feols(..., vcov="HC1")` | `regress ..., vce(robust)` | `sp.regress(..., robust="hc1")` |
# | `vcov="NW"`, `lag=L` | `newey ..., lag(L)` (time-set data) | `sp.regress(..., robust="newey", hac_lags=L)` |
# | `vcov={"CRV1": "g"}` | `regress ..., vce(cluster g)` | `sp.regress(..., cluster="g")` |
# | `feols("y ~ 1 \| x ~ z", vcov="HC1")` | `ivregress 2sls y (x = z), vce(robust) small` | `sp.ivreg("y ~ (x ~ z)", robust="hc1")` |
# | Wald test of β_k + β_l = 1 with the HAC covariance | `test lnk + lnl = 1` after `newey` | `sp.test(m, "lnk + lnl = 1")` |
#
# pyfixest's HC1 for IV multiplies by n/(n − k); Stata's `ivregress` does
# so only with `small`, which is therefore used. The notebook's joint test
# of the plan indicators in the health insurance experiment uses the
# F(5, n − k) distribution; Stata and StatsPAI use F(5, G − 1) after
# clustering, the convention followed here.
#
# **Not covered.** The figures.
#
# Original code for this chapter:
# [`ch13_Case_Studies_for_Multiple_Regression.ipynb`](original/metricsai/notebooks_colab/ch13_Case_Studies_for_Multiple_Regression.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aed_data import read
from aedfit import fitstats, scalars, summ, test_dict

# %% [markdown]
# ## 13.1 School academic performance index (API)

# %%
api = read("api99")
V = ["api99", "edparent", "meals", "englearn", "yearround", "credteach", "emerteach"]
sec13_1_summ = summ(api, V)
corr = sp.pwcorr(api, V, output="dataframe", stars=False)
sec13_1_corr = scalars(**{f"r{i + 1}_{j + 1}": float(corr.iloc[i, j]) for i in range(len(V)) for j in range(i)})
sec13_1_biv = sp.regress("api99 ~ edparent", data=api, robust="hc1")
sec13_1_biv_fit = fitstats(sec13_1_biv, F=False)
sec13_1_mult = sp.regress("api99 ~ edparent + meals + englearn + yearround + credteach + emerteach",
                          data=api, robust="hc1")
print(sec13_1_mult.summary())

# %% [markdown]
# ## 13.2 Cobb–Douglas production function, US manufacturing 1899–1922
#
# Newey–West standard errors with 3 lags, the HAC Wald test of constant
# returns to scale, and the retransformed prediction of output.

# %%
cobb = read("cobbdouglas").sort_values("year").reset_index(drop=True)
for v in ("q", "k", "l"):
    cobb[f"ln{v}"] = np.log(cobb[v].astype(float))
sec13_2_summ = summ(cobb, ["q", "k", "l", "lnq", "lnk", "lnl"])
sec13_2_cobb = sp.regress("lnq ~ lnk + lnl", data=cobb, robust="newey", hac_lags=3)
print(sec13_2_cobb.summary())
sec13_2_crs = test_dict(sp.test(sec13_2_cobb, "lnk + lnl = 1"))
ols = sp.regress("lnq ~ lnk + lnl", data=cobb)
s = np.sqrt(ols.data_info["rss"] / ols.df_resid)
cobb["q_pred"] = np.exp(s ** 2 / 2) * np.exp(np.asarray(ols.predict(cobb), float))
sec13_2_pred = summ(cobb, ["q_pred"])

# %% [markdown]
# ## 13.3 The Phillips curve and omitted-variable bias
#
# Before 1970 the curve slopes down; after 1970 it slopes up. Adding
# expected inflation restores the negative slope, and the omitted-variable
# formula b₂ = β₂ + β₃γ explains the sign change.

# %%
ph = read("phillips").sort_values("year").reset_index(drop=True)
pre = ph[ph["year"] < 1970]
post = ph[ph["year"] >= 1970]
sec13_3_pre = sp.regress("inflgdp ~ urate", data=pre, robust="newey", hac_lags=3)
sec13_3_post = sp.regress("inflgdp ~ urate", data=post, robust="newey", hac_lags=5)
post_exp = post.dropna(subset=["inflgdp1yr"])
sec13_3_aug = sp.regress("inflgdp ~ urate + inflgdp1yr", data=post_exp, robust="newey", hac_lags=5)
sec13_3_aux = sp.regress("inflgdp1yr ~ urate", data=post_exp)
b2, b3, gamma = sec13_3_aug.params["urate"], sec13_3_aug.params["inflgdp1yr"], sec13_3_aux.params["urate"]
sec13_3_ovb = scalars(predicted=b2 + b3 * gamma, actual=sec13_3_post.params["urate"])
print(sp.regtable(sec13_3_pre, sec13_3_post, sec13_3_aug))

# %% [markdown]
# ## 13.4 Automobile fuel efficiency: cluster-robust standard errors by manufacturer

# %%
auto = read("autosmpg")
sec13_4_summ = summ(auto, ["mpg", "curbwt", "hp", "torque", "year"])
sec13_4_auto = sp.regress("lmpg ~ lhp + lcurbwt + ltorque + year", data=auto, cluster="mfr")
print(sec13_4_auto.summary())

# %% [markdown]
# ## 13.5 The RAND health insurance experiment (year 1)
#
# Spending on the plan indicators (free care omitted), standard errors
# clustered by family, and the joint test that the plans do not matter.

# %%
hie = read("healthinsexp")
y1 = hie[hie["year"] == 1]
by_plan = y1.groupby("plan")["spending"].agg(["mean", "std", "count"])
print(by_plan)
sec13_5_means = scalars(**{f"mean{int(p)}": v for p, v in by_plan["mean"].items()})
sec13_5_rct = sp.regress("spending ~ coins25 + coins50 + coins95 + coinsmixed + coinsindiv", data=y1,
                         cluster="idfamily")
print(sec13_5_rct.summary())
sec13_5_joint = test_dict(sp.test(sec13_5_rct, ["coins25 = 0", "coins50 = 0", "coins95 = 0",
                                                "coinsmixed = 0", "coinsindiv = 0"]))

# %% [markdown]
# ## 13.6 Health care access in South Africa: difference in differences

# %%
acc = read("healthaccess")
cell = acc.groupby(["hightreat", "post"])["waz"].mean()
did = (cell[(1, 1)] - cell[(1, 0)]) - (cell[(0, 1)] - cell[(0, 0)])
sec13_6_means = scalars(c0=cell[(0, 0)], c1=cell[(0, 1)], t0=cell[(1, 0)], t1=cell[(1, 1)], did=did)
sec13_6_did = sp.regress("waz ~ hightreat + post + postXhigh", data=acc, cluster="idcommunity")
print(sec13_6_did.summary())

# %% [markdown]
# ## 13.7 The incumbency advantage: regression discontinuity

# %%
inc = read("incumbency")
rd = inc[inc["vote"].notna()]
sec13_7_rd = sp.regress("vote ~ win + margin", data=rd, robust="hc1")
print(sec13_7_rd.summary())

# %% [markdown]
# ## 13.8 Institutions and growth: instrumental variables
#
# OLS, the first stage (with F = t²), and 2SLS with settler mortality as
# the instrument for expropriation risk.

# %%
inst = read("institutions")
sec13_8_ols = sp.regress("logpgp95 ~ avexpr", data=inst, robust="hc1")
sec13_8_first = sp.regress("avexpr ~ logem4", data=inst, robust="hc1")
sec13_8_firstF = scalars(F=(sec13_8_first.params["logem4"] / sec13_8_first.std_errors["logem4"]) ** 2)
sec13_8_iv = sp.ivreg("logpgp95 ~ (avexpr ~ logem4)", data=inst, robust="hc1")
print(sp.regtable(sec13_8_ols, sec13_8_first, sec13_8_iv))
