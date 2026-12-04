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
# # Chapter 11 — Regression with a Binary Dependent Variable
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/11-rwabdv.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `glm(y ~ x, family = binomial(link = "probit"))` | `sp.probit("y ~ x", data=df)` | `probit y x` |
# | `glm(..., link = "logit")` | `sp.logit` | `logit` |
# | `coeftest(m, vcov. = vcovHC, type = "HC1")` | `robust="robust"` | `vce(robust)` |
# | `predict(m, newdata, type = "response")` | $\Phi(x'b)$ / $\Lambda(x'b)$ from `params` | `normal(xb)` / `invlogit(xb)` |
#
# **Standard errors of the probit and logit fits.** The coefficients are
# the same in R, Stata and StatsPAI; the robust standard errors are not.
# R's `glm()` fits by iteratively reweighted least squares, and
# `sandwich::vcovHC()` takes the *expected* information as the bread of
# the sandwich and scales HC1 by $n/(n-k)$. Stata (and StatsPAI) use the
# *observed* Hessian and $n/(n-1)$ (`robust="robust"`; StatsPAI's
# `robust="hc1"` keeps R's $n/(n-k)$ with the observed Hessian). For the logit (canonical link) the two
# Hessians coincide and only the factor differs; for the probit they do
# not (for `deny ~ pirat`: 0.537 in the book, 0.465 in Stata). The
# comparison here is with Stata.
#
# The linear probability model with two regressors uses `vcovHC()`
# without a `type`, i.e. **HC3** (`robust="hc3"`, Stata `vce(hc3)`).
#
# Original code for this chapter: [`11-ch11.Rmd`](original/11-ch11.Rmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hk_data import aer
from hkfit import scalars

# %% [markdown]
# ## 11.1 Binary dependent variables and the linear probability model
#
# R: `data(HMDA)`; `deny` as 0/1; `lm(deny ~ pirat)` with HC1 standard
# errors; then with `black` (the book renames `afam`), with HC3.

# %%
HMDA = aer("HMDA")
HMDA["deny"] = (HMDA.deny == "yes").astype(float)
HMDA["black"] = (HMDA.afam == "yes").astype(float)
print(HMDA.head())
sec11_1_lpm1 = sp.regress("deny ~ pirat", data=HMDA, robust="hc1")
sec11_1_lpm2 = sp.regress("deny ~ pirat + black", data=HMDA, robust="hc3")
print(sp.regtable(sec11_1_lpm1, sec11_1_lpm2, model_names=["HC1", "HC3"]))

plt.scatter(HMDA.pirat, HMDA.deny, s=8, color="steelblue")
g = np.array([0, 3])
plt.plot(g, sec11_1_lpm1.params.iloc[0] + sec11_1_lpm1.params.iloc[1] * g, color="darkred", lw=1.5)
plt.axhline(0, ls="--", color="darkred")
plt.axhline(1, ls="--", color="darkred")
plt.ylim(-0.4, 1.4)
plt.xlabel("P/I ratio")
plt.ylabel("Deny")
plt.title("Scatterplot Mortgage Application Denial and the Payment-to-Income Ratio")
plt.show()

# %% [markdown]
# ## 11.2 Probit and logit regression
#
# ### Probit
#
# R: `glm(deny ~ pirat, family = binomial(link = "probit"))` with robust
# standard errors; the predicted change in the denial probability when
# the P/I ratio rises from 0.3 to 0.4; then with `black`, and the
# black–white difference at P/I ratio 0.3.

# %%
sec11_2_probit = sp.probit("deny ~ pirat", data=HMDA, robust="robust")
print(sec11_2_probit.summary())
b = sec11_2_probit.params
p = stats.norm.cdf(b["Intercept"] + b["pirat"] * np.array([0.3, 0.4]))
sec11_2_probit_change = scalars(p03=p[0], p04=p[1], diff=p[1] - p[0])

sec11_2_probit2 = sp.probit("deny ~ pirat + black", data=HMDA, robust="robust")
print(sec11_2_probit2.summary())
b = sec11_2_probit2.params
p = stats.norm.cdf(b["Intercept"] + b["pirat"] * 0.3 + b["black"] * np.array([0, 1]))
sec11_2_probit2_diff = scalars(white=p[0], black=p[1], diff=p[1] - p[0])
print(sec11_2_probit2_diff.params)

# %% [markdown]
# ### Logit
#
# R: the same two models with a logit link, and the predicted
# probabilities of denial for a white and a black applicant at P/I 0.3.

# %%
sec11_2_logit = sp.logit("deny ~ pirat", data=HMDA, robust="robust")
sec11_2_logit2 = sp.logit("deny ~ pirat + black", data=HMDA, robust="robust")
print(sp.regtable(sec11_2_probit, sec11_2_logit, sec11_2_probit2, sec11_2_logit2,
                  model_names=["Probit", "Logit", "Probit", "Logit"]))
b = sec11_2_logit2.params
p = 1 / (1 + np.exp(-(b["Intercept"] + b["pirat"] * 0.3 + b["black"] * np.array([0, 1]))))
sec11_2_logit2_diff = scalars(white=p[0], black=p[1], diff=p[1] - p[0])
print(sec11_2_logit2_diff.params)

x = np.linspace(0, 3, 301)
bp, bl = sec11_2_probit.params, sec11_2_logit.params
plt.scatter(HMDA.pirat, HMDA.deny, s=8, color="steelblue")
plt.plot(x, stats.norm.cdf(bp.iloc[0] + bp.iloc[1] * x), color="black", lw=1.5, label="Probit")
plt.plot(x, 1 / (1 + np.exp(-(bl.iloc[0] + bl.iloc[1] * x))), color="red", lw=1.5, ls="--", label="Logit")
plt.ylim(-0.4, 1.4)
plt.legend()
plt.title("Probit and Logit Models of the Probability of Denial, Given P/I Ratio")
plt.show()

# %% [markdown]
# ## 11.3 Estimation and inference in the logit and probit models
#
# R: McFadden's pseudo-$R^2$, $1 - \text{deviance}/\text{null deviance}$,
# which for a binary outcome is $1 - \ln L / \ln L_0$ (Stata `e(r2_p)`).

# %%
d = sec11_2_probit2.diagnostics
sec11_3_pseudoR2 = scalars(pseudoR2=d["Pseudo R-squared"], by_hand=1 - d["Log-Likelihood"] / d["Log-Lik. (null)"])
print(sec11_3_pseudoR2.params)

# %% [markdown]
# ## 11.4 Application to the Boston HMDA data
#
# R: the sample means and shares of the variables (the book's Table 11.1;
# `chist` and `mhist` are credit-score categories 1–6 and 1–4).

# %%
yes = lambda v: (HMDA[v] == "yes").astype(float)
desc = pd.DataFrame({
    "pirat": HMDA.pirat, "hirat": HMDA.hirat, "lvrat": HMDA.lvrat, "chist": HMDA.chist,
    "mhist": HMDA.mhist, "phist": yes("phist"), "insurance": yes("insurance"),
    "selfemp": yes("selfemp"), "single": yes("single"), "hschool": yes("hschool"),
    "unemp": HMDA.unemp, "condomin": yes("condomin"), "black": HMDA.black, "deny": HMDA.deny})
sec11_4_means = scalars(**desc.mean().to_dict())
print(desc.mean().round(4))

# %% [markdown]
# R: the loan-to-value ratio in three classes (below 0.8, 0.8–0.95, above
# 0.95; `low` is the base), and six models: the linear probability model,
# a logit, and four probits, with HC1 standard errors (the book's
# `stargazer` table). R puts the interactions of model (6),
# `black * (pirat + hirat)`, after the other regressors; so do the
# formulas here.

# %%
H = HMDA.assign(**{v: yes(v) for v in ("phist", "insurance", "selfemp", "single", "hschool", "condomin")})
H["lvrat_medium"] = ((H.lvrat >= 0.8) & (H.lvrat <= 0.95)).astype(float)
H["lvrat_high"] = (H.lvrat > 0.95).astype(float)
for k in (3, 4):
    H[f"mhist{k}"] = (H.mhist == k).astype(float)
for k in (3, 4, 5, 6):
    H[f"chist{k}"] = (H.chist == k).astype(float)

base = "black + pirat + hirat + lvrat_medium + lvrat_high + chist + mhist + phist + insurance + selfemp"
extra = "single + hschool + unemp"
sec11_4_lpm = sp.regress(f"deny ~ {base}", data=H, robust="hc1")
sec11_4_logit = sp.logit(f"deny ~ {base}", data=H, robust="robust")
sec11_4_probit1 = sp.probit(f"deny ~ {base}", data=H, robust="robust")
sec11_4_probit2 = sp.probit(f"deny ~ {base} + {extra}", data=H, robust="robust")
sec11_4_probit3 = sp.probit(f"deny ~ {base} + {extra} + condomin + mhist3 + mhist4 + chist3 + chist4 + chist5 + chist6",
                            data=H, robust="robust")
sec11_4_probit4 = sp.probit(f"deny ~ {base} + {extra} + black:pirat + black:hirat", data=H, robust="robust")
models = [sec11_4_lpm, sec11_4_logit, sec11_4_probit1, sec11_4_probit2, sec11_4_probit3, sec11_4_probit4]
print(sp.regtable(*models, model_names=["(1) LPM", "(2) Logit", "(3) Probit", "(4) Probit", "(5) Probit",
                                        "(6) Probit"]))

# %% [markdown]
# R: the difference in the predicted denial probability between a black
# and a white applicant who is otherwise "average" (sample means of the
# continuous variables and the credit scores, low loan-to-value ratio, no
# bad public record, no denied insurance, not self-employed, not single,
# with a high-school diploma, not a condominium), in each model.

# %%
new = pd.DataFrame({"pirat": H.pirat.mean(), "hirat": H.hirat.mean(), "lvrat_medium": 0.0, "lvrat_high": 0.0,
                    "chist": H.chist.mean(), "mhist": H.mhist.mean(), "phist": 0.0, "insurance": 0.0,
                    "selfemp": 0.0, "black": [0.0, 1.0], "single": 0.0, "hschool": 1.0,
                    "unemp": H.unemp.mean(), "condomin": 0.0, "mhist3": 0.0, "mhist4": 0.0,
                    "chist3": 0.0, "chist4": 0.0, "chist5": 0.0, "chist6": 0.0})
new["black:pirat"] = new.black * new.pirat
new["black:hirat"] = new.black * new.hirat


def xb(fit):
    b = fit.params
    return b["Intercept"] + new[[t for t in b.index if t != "Intercept"]].to_numpy() @ b.drop("Intercept").to_numpy()


links = [lambda z: z, lambda z: 1 / (1 + np.exp(-z))] + [stats.norm.cdf] * 4
diffs = {f"m{j}": float(np.diff(link(xb(m)))[0]) for j, (m, link) in enumerate(zip(models, links), 1)}
sec11_4_black_diff = scalars(**diffs)
print(pd.Series(diffs).round(4))

# %% [markdown]
# R: in model (6), are the two interactions jointly zero, and is race
# irrelevant altogether? (`linearHypothesis(..., test = "F")` with the
# robust variance: the Wald statistic divided by the number of
# restrictions; Stata `test`, `r(chi2)/r(df)`.)

# %%
t1 = sp.test(sec11_4_probit4, ["black:pirat = 0", "black:hirat = 0"])
t2 = sp.test(sec11_4_probit4, ["black = 0", "black:pirat = 0", "black:hirat = 0"])
print(t1, t2, sep="\n")
sec11_4_F_inter = t1["chi2"] / 2
sec11_4_F_race = t2["chi2"] / 3
