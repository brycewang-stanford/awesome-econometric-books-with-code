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
# # Chapter 4 — Linear regression
#
# Baum, *An Introduction to Modern Econometrics Using Stata*, 2nd edition,
# Chapter 4, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The author's do-file is [`original/ch4.do`](original/ch4.do); the Stata
# reference run is [`stata/ch04.do`](stata/ch04.do). Results are numbered
# `ex4_1`, `ex4_2`, ... in the order of the do-file.
#
# Data: the NLSW 1988 extract (`webuse nlsw88`).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from bm_data import webuse
from bmfit import Fit, avg_elasticity, lc, mg, ordered, scalars, summ, test_dict, tst, vec

# Stata's varlist order of the main model: ttl_exp tenure grade i.(race south smsa union)
MAIN = ["ttl_exp", "tenure", "grade", "C(race)", "C(south)", "C(smsa)", "C(union)"]

# %% [markdown]
# ## Describing the data
#
# `replace grade = . if grade<6` drops the eight women with less than six
# years of schooling from every later regression.

# %%
nlsw = webuse("nlsw88")
nlsw.loc[nlsw["grade"] < 6, "grade"] = np.nan
# Stata: summarize
ex4_1 = summ(nlsw, ["age", "grade", "wage", "hours", "ttl_exp", "tenure"])
print(sp.sumstats(nlsw, vars=["age", "grade", "wage", "hours", "ttl_exp", "tenure"]))

# %%
# Stata: summarize wage, detail
pct = ["p1", "p5", "p10", "p25", "p50", "p75", "p90", "p95", "p99"]
s = sp.sumstats(nlsw, vars=["wage"], stats=pct + ["skewness", "kurtosis"], output="numeric",
                percentile_method="stata").loc["wage"]
ex4_2 = scalars(**{p: s[p.upper() if p != "p50" else "Median"] for p in pct},
                skewness=s["Skewness"], kurtosis=s["Kurtosis"])
print(s)

# %%
# Stata: generate lwage = log(wage); kdensity lwage, normal
nlsw["lwage"] = np.log(nlsw["wage"]).astype(np.float32).astype(float)
ex4_3 = summ(nlsw, ["lwage"])
fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
nlsw["wage"].plot.kde(ax=ax[0], title="wage")
nlsw["lwage"].plot.kde(ax=ax[1], title="log(wage)")
plt.show()

# %%
# Stata: table (result) (race), stat(mean wage) stat(sd wage) stat(p50 wage)
by_race = {}
for r in (1, 2, 3):
    w = nlsw.loc[nlsw["race"] == r, "wage"]
    by_race |= {f"mean{r}": w.mean(), f"sd{r}": w.std(),
                f"p50_{r}": sp.sumstats(nlsw[nlsw["race"] == r], vars=["wage"], stats=["p50"],
                                        output="numeric", percentile_method="stata").iloc[0, 0],
                f"n{r}": len(w)}
ex4_4 = scalars(**by_race)
print(pd.Series(by_race).round(3))

# %% [markdown]
# ## The basic regression and its post-estimation statistics

# %%
# Stata: regress wage ttl_exp tenure grade i.(race south smsa union)
f_main = "wage ~ ttl_exp + tenure + grade + C(race) + C(south) + C(smsa) + C(union)"
m1 = sp.regress(f_main, data=nlsw)
print(m1.summary())
ex4_5 = ordered(m1, *MAIN)

# %%
# Stata: estat ic
ic = sp.estat(m1, "ic", print_results=False)
ex4_6 = scalars(ll=ic["ll"], aic=ic["AIC"], bic=ic["BIC"])
# Stata: regress, beta
beta = sp.estat(m1, "beta", print_results=False)["beta"]
ex4_7 = vec([beta[t] for t in ex4_5.params.index if t != "Intercept"])
# Stata: estat vif
vif = sp.estat(m1, "vif", print_results=False)["vif_table"].set_index("variable")["VIF"]
ex4_8 = scalars(**{f"vif{j}": vif[t] for j, t in
                   enumerate([t for t in ex4_5.params.index if t != "Intercept"], 1)})
print(pd.Series(beta).round(4), vif.round(3), sep="\n")

# %% [markdown]
# ## Four models of wage
#
# `estimates table model1 model2 model3 model4, stat(N r2_a rmse)`.

# %%
specs = {
    "ex4_9": ("wage ~ ttl_exp + tenure + grade + C(race) + C(south) + C(smsa) + C(union)", MAIN),
    "ex4_10": ("wage ~ ttl_exp + grade + age + C(race) + C(south) + C(smsa) + C(union)",
               ["ttl_exp", "grade", "age", "C(race)", "C(south)", "C(smsa)", "C(union)"]),
    "ex4_11": ("wage ~ ttl_exp + tenure + married + C(race) + C(south) + C(union)",
               ["ttl_exp", "tenure", "married", "C(race)", "C(south)", "C(union)"]),
    "ex4_12": ("wage ~ ttl_exp + grade + c_city + C(race) + C(south) + C(union)",
               ["ttl_exp", "grade", "c_city", "C(race)", "C(south)", "C(union)"]),
}
models = {}
for eid, (f, terms) in specs.items():
    models[eid] = sp.regress(f, data=nlsw)
ex4_9, ex4_10, ex4_11, ex4_12 = (ordered(models[e], *specs[e][1]) for e in specs)
ex4_9_fit, ex4_10_fit, ex4_11_fit, ex4_12_fit = (
    scalars(r2_a=models[e].r2_adj, rmse=np.sqrt(models[e].data_info["rss"] / models[e].df_resid))
    for e in specs)
print(sp.esttab(*models.values(), stats=["N", "r2_a"]))

# %% [markdown]
# ## Hypothesis tests

# %%
# Stata: test ttl_exp / test ttl_exp = 0.33 / test 1.south + 1.smsa = 0.7
ex4_13 = test_dict(sp.test(m1, "ttl_exp = 0"))
ex4_14 = test_dict(sp.test(m1, "ttl_exp = 0.33"))
ex4_15 = test_dict(sp.test(m1, "C(south)[T.1.0] + C(smsa)[T.1.0] = 0.7"))
# Stata: lincom 1.south + 1.smsa
ex4_15_lc = lc(sp.lincom(m1, "C(south)[T.1.0] + C(smsa)[T.1.0]"))
# Stata: test grade = 10 * tenure
ex4_16 = test_dict(sp.test(m1, "grade = 10*tenure"))
print(ex4_13.params.round(4).to_dict(), ex4_15.params.round(4).to_dict(), ex4_15_lc.params.to_dict())

# %% [markdown]
# **Constrained least squares.** StatsPAI has no `cnsreg`. A linear
# constraint can be imposed by substitution: with `smsa = 0.7 - south`, the
# model becomes the regression of `wage - 0.7 smsa` on `south - smsa` and the
# other regressors, with the same residuals and degrees of freedom as
# `cnsreg`. The coefficient of `smsa` is `0.7 - b[south]`, with the standard
# error of `b[south]`.

# %%
# Stata: constraint def 1 1.south + 1.smsa = 0.7; cnsreg wage ..., constraints(1)
c = nlsw.copy()
c["wage_c"] = c["wage"] - 0.7 * c["smsa"]
c["south_smsa"] = c["south"] - c["smsa"]
cns = sp.regress("wage_c ~ ttl_exp + tenure + grade + C(race) + south_smsa + C(union)", data=c)
b, se = cns.params.copy(), cns.std_errors.copy()
smsa_b = 0.7 - b["south_smsa"]
names = ["ttl_exp", "tenure", "grade", "C(race)[T.2.0]", "C(race)[T.3.0]", "south_smsa",
         "smsa", "C(union)[T.1.0]", "Intercept"]
b["smsa"], se["smsa"] = smsa_b, se["south_smsa"]
ex4_17 = Fit(b[names], se[names], int(cns.nobs))
print(pd.DataFrame({"b": b[names], "se": se[names]}).rename(index={"south_smsa": "south"}))

# %%
# Stata: test 2.race 3.race / testparm i.race / test (2.race 3.race) (grade = 10 * tenure)
ex4_18 = test_dict(sp.test(m1, ["C(race)[T.2.0] = 0", "C(race)[T.3.0] = 0"]))
ex4_19 = test_dict(sp.test(m1, ["C(race)[T.2.0] = 0", "C(race)[T.3.0] = 0"]))
ex4_20 = test_dict(sp.test(m1, ["C(race)[T.2.0] = 0", "C(race)[T.3.0] = 0", "grade = 10*tenure"]))
# Stata: testnl _b[ttl_exp] * _b[grade] = 0.1 -- the Wald test of the delta-method estimate
w = sp.nlcom(m1, "ttl_exp*grade - 0.1")
ex4_21 = tst(w["z"] ** 2, 1, w["pvalue"])
# Stata: nlcom _b[ttl_exp] * _b[grade]
nl = sp.nlcom(m1, "ttl_exp*grade")
ex4_21_nl = Fit(pd.Series({"est1": nl["estimate"]}), pd.Series({"est1": nl["se"]}))
print(ex4_20.params.to_dict(), ex4_21.params.to_dict(), nl["estimate"], nl["se"])

# %% [markdown]
# **Non-nested models.** The user-written `nnest` (Impavido) reports the
# Davidson–MacKinnon J test and the Cox–Pesaran test of two non-nested
# models. StatsPAI has neither; both are a few auxiliary regressions,
# written out below as `nnest.ado` computes them on the common sample.

# %%
# Stata: quietly regress wage ttl_exp tenure grade south smsa union; nnest hours tenure grade union
x1 = ["ttl_exp", "tenure", "grade", "south", "smsa", "union"]
x2 = ["hours", "tenure", "grade", "union"]
nn = nlsw.dropna(subset=["wage"] + x1 + x2).copy()
r1 = sp.regress("wage ~ " + " + ".join(x1), data=nn)
r2 = sp.regress("wage ~ " + " + ".join(x2), data=nn)
nn["yhat1"], nn["yhat2"] = r1.fitted_values(), r2.fitted_values()
N = len(nn)
s2m1, s2m2 = r1.data_info["rss"] / N, r2.data_info["rss"] / N
J_m1 = sp.regress("wage ~ " + " + ".join(x1) + " + yhat2", data=nn).tvalues["yhat2"]
J_m2 = sp.regress("wage ~ " + " + ".join(x2) + " + yhat1", data=nn).tvalues["yhat1"]


def cox(yhat_own, x_own, x_other, s2_own, s2_other):
    aux = sp.regress(f"{yhat_own} ~ " + " + ".join(x_other), data=nn)
    s2_cross = s2_own + aux.data_info["rss"] / N
    nn["_u"] = aux.residuals()
    aux2 = sp.regress("_u ~ " + " + ".join(x_own), data=nn)
    c12 = N / 2 * np.log(s2_other / s2_cross)
    return c12 / np.sqrt(s2_own * aux2.data_info["rss"] / s2_cross ** 2)


ex4_22 = scalars(J_m1=J_m1, J_m2=J_m2, cox_m1=cox("yhat1", x1, x2, s2m1, s2m2),
                 cox_m2=cox("yhat2", x2, x1, s2m2, s2m1), n=N)
print(ex4_22.params.round(4))

# %% [markdown]
# ## Prediction intervals
#
# The first 100 observations, `predict, stdp` and a 95% interval for the
# conditional mean.

# %%
# Stata: quietly regress wage ttl_exp if _n <= 100; predict xb; predict stdpred, stdp
first = nlsw.iloc[:100].copy()
ex4_23 = sp.regress("wage ~ ttl_exp", data=first)
infl = sp.influence_measures(ex4_23)
first["xb"] = ex4_23.fitted_values()
first["stdpred"] = infl["stdp"].to_numpy()
tval = stats.t.ppf(0.975, ex4_23.df_resid)
first["uplim"] = first["xb"] + tval * first["stdpred"]
first["lowlim"] = first["xb"] - tval * first["stdpred"]
ex4_23_pi = summ(first, ["stdpred", "uplim", "lowlim"])
srt = first.sort_values("ttl_exp")
plt.scatter(srt["ttl_exp"], srt["wage"], s=10, facecolors="none", edgecolors="k")
plt.plot(srt["ttl_exp"], srt["xb"])
plt.fill_between(srt["ttl_exp"], srt["lowlim"], srt["uplim"], alpha=0.25)
plt.xlabel("ttl_exp"); plt.ylabel("Actual and predicted wage")
plt.show()

# %% [markdown]
# ## Margins
#
# The data are reloaded (`webuse nlsw88, clear`), so `grade` is again
# complete.

# %%
nlsw = webuse("nlsw88")
# Stata: quietly regress wage ttl_exp tenure grade i.(south smsa union)
m2 = sp.regress("wage ~ ttl_exp + tenure + grade + C(south) + C(smsa) + C(union)", data=nlsw)
ex4_24 = ordered(m2, "ttl_exp", "tenure", "grade", "C(south)", "C(smsa)", "C(union)")
# Stata: margins south / margins south#union
ex4_25 = mg(sp.margins_at(m2, nlsw, at={"south": [0, 1]}))
ex4_26 = mg(sp.margins_at(m2, nlsw, at={"south": [0, 1], "union": [0, 1]}))
# Stata: margins, at(grade=(8 12 14 16 18)) / margins smsa, at(grade=(8 12 14 16 18))
grades = [8, 12, 14, 16, 18]
ex4_27 = mg(sp.margins_at(m2, nlsw, at={"grade": grades}))
t = sp.margins_at(m2, nlsw, at={"grade": grades, "smsa": [0, 1]})
ex4_28 = mg(t)
print(t)

# %%
# Stata: regress wage i.union##c.ttl_exp tenure c.grade##c.grade i.(race south smsa)
f3 = ("wage ~ C(union) + ttl_exp + C(union):ttl_exp + tenure + grade + I(grade**2)"
      " + C(race) + C(south) + C(smsa)")
m3 = sp.regress(f3, data=nlsw)
print(m3.summary())
ex4_29 = ordered(m3, "C(union)[T.1.0]", "ttl_exp", "C(union)[T.1.0]:ttl_exp", "tenure", "grade",
                 "I(grade ** 2)", "C(race)", "C(south)", "C(smsa)")
# Stata: margins, at(ttl_exp=(6 9 13 15 18) grade=(8 12 14 16 18)); marginsplot
grid = sp.margins_at(m3, nlsw, at={"ttl_exp": [6, 9, 13, 15, 18], "grade": grades})
ex4_30 = mg(grid)
for g, part in grid.groupby("grade"):
    plt.plot(part["ttl_exp"], part["margin"], marker="o", label=f"grade={g}")
plt.xlabel("ttl_exp"); plt.ylabel("Predicted wage"); plt.legend()
plt.show()

# %%
# Stata: margins, dydx(*)
dydx = sp.margins(m3, nlsw, variables=["union", "ttl_exp", "tenure", "grade", "race", "south", "smsa"])
ex4_31 = mg(dydx)
print(dydx)

# %% [markdown]
# `margins, dydx(ttl_exp) over(union)` averages the effect of experience
# within each union group: `sp.margins(..., subset=)`. In this model it is
# `b[ttl_exp] + b[union#ttl_exp] × union`, so the test that the two are
# equal is the test of the interaction coefficient.

# %%
# Stata: margins, dydx(ttl_exp) over(union) post; test 0.union == 1.union
over_u = pd.concat([sp.margins(m3, nlsw, variables=["ttl_exp"], subset=f"union == {u}")
                    for u in (0, 1)])
ex4_32 = mg(over_u)
ex4_32_test = test_dict(sp.test(m3, "C(union)[T.1.0]:ttl_exp = 0"))
print(over_u)

# %% [markdown]
# **Elasticities.** `sp.margins` has no `eyex()`. The average elasticity
# is the mean over the sample of `(dŷ/dx) · x / ŷ`; its standard error
# comes from the delta method with the gradient taken numerically, as
# Stata's `margins` does (`avg_elasticity` in [`bmfit.py`](bmfit.py)).

# %%
# Stata: margins, eyex(ttl_exp tenure grade)
el = pd.DataFrame([avg_elasticity(m3, nlsw, v) for v in ["ttl_exp", "tenure", "grade"]],
                  index=["ttl_exp", "tenure", "grade"], columns=["eyex", "se"])
ex4_33 = mg(el, "eyex")
print(el)

# %%
# Stata: margins, over(industry)
ind = sp.predictions(m3, by="industry", df="model")
ind = ind[ind["industry"].notna()].sort_values("industry")
ex4_34 = mg(ind.rename(columns={"std_error": "se"}), "estimate")
# Stata: margins, dydx(grade) over(industry union)
cells = []
for (i, u), _ in nlsw.loc[m3.sample_index].dropna(subset=["industry"]).groupby(["industry", "union"]):
    cells.append(sp.margins(m3, nlsw, variables=["grade"],
                            subset=(nlsw["industry"] == i) & (nlsw["union"] == u)).assign(industry=i, union=u))
over_iu = pd.concat(cells)
ex4_35 = mg(over_iu)
print(over_iu[["industry", "union", "dy/dx", "se"]].round(4).to_string(index=False))

# %%
PARITY_NOTES = {
    "ex4_17": "cnsreg by substitution (smsa = 0.7 - south); `south` is the coefficient of south - smsa",
    "ex4_21": "testnl as the Wald test of sp.nlcom(ttl_exp*grade - 0.1)",
    "ex4_22": "nnest's J and Cox-Pesaran statistics from auxiliary sp.regress fits",
    "ex4_32_test": "test 0.union == 1.union after margins, post: the interaction coefficient's test",
    "ex4_33": "margins, eyex(): delta method by hand (sp.margins has no elasticities)",
}
