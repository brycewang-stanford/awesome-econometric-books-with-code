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
# # Chapter 6 — Regression with non-i.i.d. errors
#
# Baum, *An Introduction to Modern Econometrics Using Stata*, 2nd edition,
# Chapter 6, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The author's do-file is [`original/ch6.do`](original/ch6.do); the Stata
# reference run is [`stata/ch06.do`](stata/ch06.do). Results are numbered
# `ex6_1`, `ex6_2`, ... in the order of the do-file.
#
# The book is written for Stata 19. Two of its commands have no Stata 18
# counterpart: `vce(hc3 children)` (shown here, not compared) and
# `regress ..., vce(hac bartlett 5)`, whose Stata 18 equivalent is
# `newey ..., lag(5)`.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bm_data import read
from bmfit import f32, scalars, summ

# %% [markdown]
# ## Heteroskedasticity-robust and cluster-robust standard errors

# %%
fertil = read("fertil2")
f = "ceb ~ age + agefbrth + contracept"
# Stata: quietly regress ceb age agefbrth contracept
ex6_1 = sp.regress(f, data=fertil)
ex6_1_sum = summ(fertil.loc[ex6_1.sample_index], ["ceb", "age", "agefbrth", "contracept", "children"])
# Stata: vce(robust) / vce(hc2) / vce(hc3)
ex6_2 = sp.regress(f, data=fertil, robust="hc1")
ex6_3 = sp.regress(f, data=fertil, robust="hc2")
ex6_4 = sp.regress(f, data=fertil, robust="hc3")
print(sp.esttab(ex6_1, ex6_2, ex6_3, ex6_4, se=True))

# %%
# Stata: vce(cluster children) / vce(hc2 children) / vce(hc3 children)
ex6_5 = sp.regress(f, data=fertil, cluster="children")
ex6_6 = sp.regress(f, data=fertil, cluster="children", vce="cr2")
clu_hc3 = sp.regress(f, data=fertil, cluster="children", vce="cr3")
print(pd.DataFrame({"cluster": ex6_5.std_errors, "CR2": ex6_6.std_errors, "CR3": clu_hc3.std_errors}))

# %% [markdown]
# **Two-way clustering.** `sp.regress(cluster=[a, b])` scales the whole
# variance by one factor based on the smaller number of clusters;
# `sp.twoway_cluster` scales each of the three parts by its own
# `G/(G-1)`, as Stata 18's `vce(cluster children educ)` does.

# %%
# Stata: regress ceb age agefbrth contracept, vce(cluster children educ)
ex6_7 = sp.twoway_cluster(ex6_1, fertil, "children", "educ")
print(ex6_7.summary())
ex6_7_corr = fertil.loc[ex6_1.sample_index, ["children", "educ"]].corr().iloc[0, 1]

# %% [markdown]
# ## HAC standard errors

# %%
uk = read("ukrates").sort_values("month").reset_index(drop=True)
ex6_8 = summ(uk, ["rs", "r20"])
uk["D_rs"] = uk["rs"].diff()
uk["LD_r20"] = uk["r20"].diff().shift(1)
# Stata: regress D.rs LD.r20
ex6_9 = sp.regress("D_rs ~ LD_r20", data=uk)
# Stata 18: newey D.rs LD.r20, lag(5)   (book: regress D.rs LD.r20, vce(hac bartlett 5))
ex6_10 = sp.regress("D_rs ~ LD_r20", data=uk.dropna(subset=["D_rs", "LD_r20"]),
                    robust="newey", hac_lags=5)
print(sp.esttab(ex6_9, ex6_10, se=True))

# %% [markdown]
# ## Testing for heteroskedasticity

# %%
hp = read("hprice2a")
# Stata: regress lprice rooms crime ldist
ex6_11 = sp.regress("lprice ~ rooms + crime + ldist", data=hp)
# Stata: estat hettest, iid  (fitted values) / estat hettest rooms crime ldist, iid
bp = sp.estat(ex6_11, "hettest", variables="fitted", version="iid", print_results=False)
bp3 = sp.estat(ex6_11, "hettest", variables="rhs", version="iid", print_results=False)
# Stata: whitetst  (White's general test)
wh = sp.estat(ex6_11, "white", print_results=False)


def chi2(r):
    return scalars(stat=r["statistic"], df=r["df"], p=r["pvalue"])


ex6_11_bp, ex6_11_bp3, ex6_11_white = chi2(bp), chi2(bp3), chi2(wh)
print(bp["statistic"], bp3["statistic"], wh["statistic"])

# %%
# Stata: regress lprice rooms crime ldist [aw=1/(c.rooms#c.rooms)]
hp["w"] = 1 / hp["rooms"] ** 2
ex6_12 = sp.regress("lprice ~ rooms + crime + ldist", data=hp, weights="w")

# %% [markdown]
# ## Groupwise heteroskedasticity: feasible GLS by state

# %%
ne = read("nedata")
ex6_13 = summ(ne, ["dpipc"])
# Stata: regress dpipc year; predict eps, residual; robvar eps, by(state)
ex6_14 = sp.regress("dpipc ~ year", data=ne)
ne["eps"] = ex6_14.residuals()
rv = sp.robvar(ne, "eps", "state")
print(rv)
ex6_14_robvar = scalars(w0=rv.statistic, df1=rv.df[0], df2=rv.df[1], w50=rv.estimates["W50"],
                        w10=rv.estimates["W10"])

# %%
# Stata: by state: egen sd_eps = sd(eps); generate gw_wt = 1/sd_eps^2
ne["sd_eps"] = f32(ne.groupby("state")["eps"].transform("std"))
ne["gw_wt"] = 1 / ne["sd_eps"] ** 2
ex6_15 = scalars(**{f"sd{j}": v for j, v in enumerate(ne.groupby("state")["sd_eps"].first(), 1)})
print(ne.groupby("state")[["sd_eps", "gw_wt"]].mean())
# Stata: regress dpipc year [aw=gw_wt]
ex6_16 = sp.regress("dpipc ~ year", data=ne, weights="gw_wt")

# %% [markdown]
# ## Weighting by size

# %%
ps = read("pubschl")
ex6_17 = summ(ps, ["read_scr", "expn_stu", "comp_stu", "meal_pct", "enrl_tot"])
ex6_18 = sp.regress("read_scr ~ expn_stu + comp_stu + meal_pct", data=ps)
# Stata: regress ... [aw=enrl_tot]
ex6_19 = sp.regress("read_scr ~ expn_stu + comp_stu + meal_pct", data=ps, weights="enrl_tot")
print(sp.esttab(ex6_18, ex6_19, se=True))

# %% [markdown]
# ## Serial correlation

# %%
# Stata: regress D.rs LD.r20; estat bgodfrey, lags(6); wntestq eps
uk_s = uk.dropna(subset=["D_rs", "LD_r20"]).reset_index(drop=True)
ols = sp.regress("D_rs ~ LD_r20", data=uk_s)
bg = sp.estat(ols, "bgodfrey", lags=6, print_results=False)
ex6_20_bg = scalars(stat=bg["statistic"], p=bg["pvalue"])
q = sp.corrgram(pd.Series(ols.residuals()))
ex6_20_q = scalars(stat=q["Q"].iloc[-1], df=len(q), p=q["Prob>Q"].iloc[-1])
print(bg["statistic"], q.tail(3))
fig, ax = plt.subplots(figsize=(6, 3))
ax.bar(range(1, len(q) + 1), q["AC"]); ax.set_title("Autocorrelations of the residuals")
plt.show()

# %%
# Stata: prais D.rs LD.r20
ex6_21 = sp.prais("D_rs ~ LD_r20", data=uk_s)
info = ex6_21.model_info
ex6_21_rho = scalars(rho_ar1=info["rho"], dw0=info["dw_original"], dw=info["dw_transformed"])
print(ex6_21.summary())

# %%
PARITY_NOTES = {
    "ex6_10": "book: regress, vce(hac bartlett 5) (Stata 19); reference: newey, lag(5)",
}
