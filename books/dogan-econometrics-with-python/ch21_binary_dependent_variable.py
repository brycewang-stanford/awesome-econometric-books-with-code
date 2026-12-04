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
# # Chapter 21 — Regression with a Binary Dependent Variable
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*
# ([Chapter 21](https://osmdogan.github.io/Python_Book/Chapter11-BinaryDependentVariable.html)):
# race and mortgage denials in the Boston HMDA data, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata reference:
# [`stata/ch21.do`](stata/ch21.do).
#
# The book's `cov_type="HC1"` is `robust="hc1"` after `sp.regress` and
# `robust="robust"` (Stata `vce(robust)`) after `sp.probit` / `sp.logit`.
# Predicted probabilities and their differences come from `sp.margins_at`
# (Stata `margins, at()`), which adds delta-method standard errors that the
# book does not report.
#
# Original code for this chapter:
# [`Chapter11-BinaryDependentVariable.qmd`](original/Chapter11-BinaryDependentVariable.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from dg_data import read
from dgfit import Fit, mg, scalars, summ

mydata = read("hmda.csv")


def fit_stats(m):
    """N, log likelihood, AIC and BIC (Stata: estat ic)."""
    d = m.diagnostics
    return scalars(N=m.nobs, ll=d["Log-Likelihood"], aic=d["AIC"], bic=d["BIC"])


def contrast(m, at, data=mydata):
    """Difference between the two predictions of an at() grid (second minus first)."""
    c = sp.margins_at(m, data, at=at, contrast="first")
    return Fit(pd.Series({"est": c["contrast"].iloc[0]}), pd.Series({"est": c["se"].iloc[0]}))


# %% [markdown]
# ## Binary dependent variables and the linear probability model (Table 21.1)

# %%
# Stata: summarize deny pirat black, detail
sec21_1_summ = summ(mydata, ["deny", "pirat", "black"])
sp.sumstats(mydata, vars=["deny", "pirat", "black"], percentile_method="stata")

# %%
# Stata: regress deny pirat, vce(robust)
sec21_2_lpm1 = sp.regress("deny ~ pirat", data=mydata, robust="hc1")
# Stata: regress deny pirat black, vce(robust)
sec21_2_lpm2 = sp.regress("deny ~ pirat + black", data=mydata, robust="hc1")
pd.DataFrame({"Model 1": sec21_2_lpm1.params, "Model 2": sec21_2_lpm2.params}).round(3)

# %%
plt.figure(figsize=(6, 4))
plt.scatter(mydata["pirat"], mydata["deny"], color="black", s=15)
xs = np.linspace(0, 3, 300)
b = sec21_2_lpm1.params
plt.plot(xs, b["Intercept"] + b["pirat"] * xs, color="steelblue", linewidth=1)
plt.axhline(y=1, color="darkred", linestyle="--", linewidth=0.8)
plt.axhline(y=0, color="darkred", linestyle="--", linewidth=0.8)
plt.xlabel("P/I ratio")
plt.ylabel("Deny")
plt.ylim(-0.4, 1.4)
plt.show()

# %% [markdown]
# ## Probit and logit regression
#
# ### Probit
#
# With β₀ = −2, β₁ = 3 and X = 0.4, the probit probability is Φ(−0.8).

# %%
# Stata: display normal(-2 + 3*0.4)
sec21_3_phi = stats.norm.cdf(-2 + 3 * 0.4)
print("Predicted probability:", round(sec21_3_phi, 3))

# %%
# Stata: probit deny pirat, vce(robust)
sec21_4_probit1 = sp.probit("deny ~ pirat", data=mydata, robust="robust")
# Stata: probit deny pirat black, vce(robust)
sec21_4_probit2 = sp.probit("deny ~ pirat + black", data=mydata, robust="robust")
# Stata: estat ic
sec21_4_probit1_fit = fit_stats(sec21_4_probit1)
sec21_4_probit2_fit = fit_stats(sec21_4_probit2)
pd.DataFrame({"Model 1": sec21_4_probit1.params, "Model 2": sec21_4_probit2.params}).round(3)

# %%
# Stata (after probit deny pirat): margins, at(pirat=(0.3 0.4)); lincom _b[2._at] - _b[1._at]
sec21_5_probit1_pdiff = contrast(sec21_4_probit1, {"pirat": [0.3, 0.4]})
print("Difference in predicted probabilities:", round(sec21_5_probit1_pdiff.params["est"], 3))

# Stata (after probit deny pirat black): margins, at(pirat=0.3 black=(0 1))
p = sp.margins_at(sec21_4_probit2, mydata, at={"pirat": [0.3], "black": [0, 1]})
sec21_5_probit2_pred = mg(p)
sec21_5_probit2_pdiff = contrast(sec21_4_probit2, {"pirat": [0.3], "black": [0, 1]})
print("White applicant:", round(p["margin"].iloc[0], 3), " black applicant:", round(p["margin"].iloc[1], 3),
      " difference:", round(sec21_5_probit2_pdiff.params["est"], 3))

# %% [markdown]
# ### Partial effects: at the average (PEA) and averaged over the sample (APE)

# %%
# Stata: margins, dydx(*) atmeans
sec21_6_probit1_pea = mg(sp.margins(sec21_4_probit1, mydata, method="mem"))
# Stata: margins, dydx(*)
sec21_6_probit1_ape = mg(sp.margins(sec21_4_probit1, mydata, method="ame"))
sec21_6_probit2_pea = mg(sp.margins(sec21_4_probit2, mydata, method="mem"))
sec21_6_probit2_ape = mg(sp.margins(sec21_4_probit2, mydata, method="ame"))
sp.margins(sec21_4_probit2, mydata, method="ame")

# %% [markdown]
# ### Logit

# %%
# Stata: logit deny pirat, vce(robust)
sec21_7_logit1 = sp.logit("deny ~ pirat", data=mydata, robust="robust")
# Stata: logit deny pirat black, vce(robust)
sec21_7_logit2 = sp.logit("deny ~ pirat + black", data=mydata, robust="robust")
sec21_7_logit1_fit = fit_stats(sec21_7_logit1)
sec21_7_logit2_fit = fit_stats(sec21_7_logit2)
pd.DataFrame({"Model 1": sec21_7_logit1.params, "Model 2": sec21_7_logit2.params}).round(3)

# %%
# Stata (after logit deny pirat black): margins, at(pirat=0.3 black=(0 1))
p = sp.margins_at(sec21_7_logit2, mydata, at={"pirat": [0.3], "black": [0, 1]})
sec21_8_logit2_pred = mg(p)
sec21_8_logit2_pdiff = contrast(sec21_7_logit2, {"pirat": [0.3], "black": [0, 1]})
print("White applicant:", round(p["margin"].iloc[0], 3), " black applicant:", round(p["margin"].iloc[1], 3),
      " difference:", round(sec21_8_logit2_pdiff.params["est"], 2))

# %%
# Probit and logit predicted probabilities (the coefficients do not depend on the VCE)
xs = pd.DataFrame({"pirat": np.linspace(0, 3, 300)})
plt.figure(figsize=(6, 4))
plt.scatter(mydata["pirat"], mydata["deny"], s=15, c="black")
plt.plot(xs.pirat, sec21_4_probit1.predict(xs), lw=1, color="blue", label="Probit model")
plt.plot(xs.pirat, sec21_7_logit1.predict(xs), lw=1, color="red", linestyle="--", label="Logit model")
plt.axhline(y=1, linestyle="--", color="black")
plt.axhline(y=0, linestyle="--", color="black")
plt.xlabel("P/I ratio")
plt.ylabel("Deny")
plt.ylim(-0.4, 1.4)
plt.legend(loc="upper right", frameon=False, fontsize=9)
plt.show()

# %% [markdown]
# ### Measures of fit (logit models)

# %%
# Stata: e(r2_p) after logit
sec21_9_logit1_r2p = sec21_7_logit1.model_info["pseudo_r2"]
sec21_9_logit2_r2p = sec21_7_logit2.model_info["pseudo_r2"]
pd.DataFrame({"Pseudo R^2": [sec21_9_logit1_r2p, sec21_9_logit2_r2p],
              "AIC": [m.model_info["aic"] for m in (sec21_7_logit1, sec21_7_logit2)],
              "BIC": [m.model_info["bic"] for m in (sec21_7_logit1, sec21_7_logit2)]},
             index=["Model 1", "Model 2"]).round(3)

# %% [markdown]
# ## Application to the Boston HMDA data
#
# The loan-to-value ratio in three classes, as `pd.cut` makes them:
# (0, 0.799], (0.799, 0.95] and (0.95, 1.95]; "low" is the base level.

# %%
df = mydata.copy()
df["lvrat_s"] = pd.cut(df["lvrat"], [0, .799, .95, 1.95], labels=["low", "medium", "high"])
counts = df["lvrat_s"].value_counts()
# Stata: count if lvrat_s == 1 (2, 3)
sec21_10_lvrat_s = scalars(low=counts["low"], medium=counts["medium"], high=counts["high"])
counts.to_frame().T

# %%
# Stata: summarize deny-hschool, detail (Table 21.7)
allvars = ["deny", "pirat", "hirat", "lvrat", "chist", "mhist", "phist", "unemp", "selfemp",
           "insurance", "condomin", "black", "single", "hschool"]
sec21_11_summ = summ(df, allvars)
sp.sumstats(df, vars=allvars, percentile_method="stata")

# %% [markdown]
# ### Table 21.8 — Mortgage denial regressions
#
# The book writes model 5's credit-history indicators as `I(mhist==3)` and
# so on; here they are columns of their own, `mhist3` … `chist6`, as Stata's
# varlist has them (and as `sp.margins_at` can then set them; see the
# problems file).

# %%
for v, ks in (("mhist", (3, 4)), ("chist", (3, 4, 5, 6))):
    for k in ks:
        df[f"{v}{k}"] = (df[v] == k).astype(float)

base = "black + pirat + hirat + C(lvrat_s) + chist + mhist + phist + insurance + selfemp"
f4 = base + " + single + hschool + unemp"
f5 = f4 + " + condomin + mhist3 + mhist4 + chist3 + chist4 + chist5 + chist6"
f6 = "black*(pirat + hirat) + C(lvrat_s) + chist + mhist + phist + insurance + selfemp + single + hschool + unemp"
# Stata: regress deny i.lvrat_s black pirat hirat chist mhist phist insurance selfemp, vce(robust)
sec21_12_m1 = sp.regress(f"deny ~ {base}", data=df, robust="hc1")
# Stata: logit deny i.lvrat_s black pirat hirat chist mhist phist insurance selfemp, vce(robust)
sec21_12_m2 = sp.logit(f"deny ~ {base}", data=df, robust="robust")
# Stata: probit deny i.lvrat_s black pirat hirat chist mhist phist insurance selfemp, vce(robust)
sec21_12_m3 = sp.probit(f"deny ~ {base}", data=df, robust="robust")
# Stata: probit deny i.lvrat_s black ... selfemp single hschool unemp, vce(robust)
sec21_12_m4 = sp.probit(f"deny ~ {f4}", data=df, robust="robust")
# Stata: probit deny i.lvrat_s black ... unemp condomin mhist3 mhist4 chist3-chist6, vce(robust)
sec21_12_m5 = sp.probit(f"deny ~ {f5}", data=df, robust="robust")
# Stata: probit deny i.lvrat_s black pirat hirat c.black#c.pirat c.black#c.hirat chist ... unemp, vce(robust)
sec21_12_m6 = sp.probit(f"deny ~ {f6}", data=df, robust="robust")
hmda_models = [sec21_12_m1, sec21_12_m2, sec21_12_m3, sec21_12_m4, sec21_12_m5, sec21_12_m6]
for k, m in enumerate(hmda_models, start=1):
    globals()[f"sec21_12_m{k}_fit"] = fit_stats(m)
pd.DataFrame({f"Model {k}": m.params for k, m in enumerate(hmda_models, start=1)}).round(3).astype(object).fillna("")

# %% [markdown]
# ### Table 21.9 — Difference in denial probabilities, black vs white applicant
#
# Every other regressor at the book's values: the sample means of `pirat`,
# `hirat`, `chist`, `mhist` and `unemp`, a medium loan-to-value ratio, a high
# school diploma, and zero for the other indicators (in model 5 the
# credit-history indicators are zero, as `I(mhist==3)` is at the mean of
# `mhist`).

# %%
point = {"pirat": df["pirat"].mean(), "hirat": df["hirat"].mean(), "lvrat_s": "medium",
         "chist": df["chist"].mean(), "mhist": df["mhist"].mean(), "phist": 0, "insurance": 0,
         "selfemp": 0, "single": 0, "hschool": 1, "unemp": df["unemp"].mean(), "condomin": 0,
         "mhist3": 0, "mhist4": 0, "chist3": 0, "chist4": 0, "chist5": 0, "chist6": 0}
uses = {1: base, 2: base, 3: base, 4: f4, 5: f5, 6: f6}
for k, m in enumerate(hmda_models, start=1):
    at = {"black": [0, 1]} | {v: [x] for v, x in point.items() if v in uses[k].replace("(", " ").replace(")", " ").split()}
    # Stata: margins, at(black=(0 1) pirat=... ) post; lincom _b[2._at] - _b[1._at]
    globals()[f"sec21_13_m{k}_pdiff"] = contrast(m, at, data=df)
pd.DataFrame({"Difference in denial probability": [globals()[f"sec21_13_m{k}_pdiff"].params["est"]
                                                    for k in range(1, 7)]},
             index=[f"Model {k}" for k in range(1, 7)]).round(3)

# %% [markdown]
# ### Do the interactions matter? (model 6)
#
# The book's `f_test` reports F = W/2 for the two restrictions; Stata's
# `test` after `probit` reports the Wald χ² W.

# %%
# Stata: test c.black#c.pirat c.black#c.hirat
t = sp.test(sec21_12_m6, ["black:pirat = 0", "black:hirat = 0"])
sec21_14_interact = scalars(chi2=t["chi2"], p=t["pvalue"])
print(f"chi2(2) = {t['chi2']:.4f}, F = chi2/2 = {t['chi2'] / 2:.4f}, p = {t['pvalue']:.4f}")
