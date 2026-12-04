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
# # Chapter 1 — Introduction
#
# Kleiber and Zeileis, *Applied Econometrics with R* (2008), Chapter 1, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The R code is
# the book's demo `demo("Ch-Intro", package = "AER")`; the Stata reference is
# [`stata/ch01.do`](stata/ch01.do).
#
# Two first examples: the demand for economics journals, and a wage
# equation fitted by least squares and by quantile regression.
#
# Original code for this chapter: [`Ch-Intro.R`](original/demo/Ch-Intro.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from kz_data import load
from kzfit import Fit, scalars

# %% [markdown]
# ## 1.1 An introductory R session: demand for economics journals
#
# R: `lm(log(subs) ~ log(price/citations), data = Journals)`

# %%
Journals = load("Journals")
Journals["citeprice"] = Journals["price"] / Journals["citations"]
print(Journals.shape)

# Stata: regress lsubs lciteprice
sec1_1_journals = sp.regress("np.log(subs) ~ np.log(citeprice)", data=Journals)
print(sec1_1_journals.summary())

# %%
fig, ax = plt.subplots()
ax.scatter(np.log(Journals["citeprice"]), np.log(Journals["subs"]), s=10)
grid = np.linspace(np.log(Journals["citeprice"]).min(), np.log(Journals["citeprice"]).max(), 50)
ax.plot(grid, sec1_1_journals.params.iloc[0] + sec1_1_journals.params.iloc[1] * grid, color="k")
ax.set_xlabel("log(price/citations)")
ax.set_ylabel("log(subs)")
plt.show()

# %% [markdown]
# ## 1.1 Wage equation: least squares and quantile regression
#
# R: `lm(log(wage) ~ experience + I(experience^2) + education, data = CPS1985)`
# and `rq(..., tau = seq(0.2, 0.8, by = 0.15))`. `quantreg::summary.rq`
# reports rank-inversion intervals; here the standard errors are those of
# Stata's `qreg` (StatsPAI's default), with identical coefficients.

# %%
cps = load("CPS1985")
cps["lwage"] = np.log(cps["wage"])
formula = "lwage ~ experience + I(experience**2) + education"

# Stata: regress lwage experience exper2 education
sec1_1_cps_lm = sp.regress(formula, data=cps)
print(sec1_1_cps_lm.summary())

# Stata: qreg lwage experience exper2 education, quantile(0.2) ... quantile(0.8)
taus = [0.2, 0.35, 0.5, 0.65, 0.8]
cps_rq = {tau: sp.qreg(cps, formula=formula, quantile=tau) for tau in taus}
sec1_1_rq20, sec1_1_rq35, sec1_1_rq50, sec1_1_rq65, sec1_1_rq80 = (cps_rq[t] for t in taus)
print(pd.DataFrame({tau: r.params for tau, r in cps_rq.items()}))

# %% [markdown]
# Predictions over experience at the mean education: the least-squares fit
# with a 95% prediction interval, and the five quantile lines.

# %%
cps2 = pd.DataFrame({"education": cps["education"].mean(),
                     "experience": np.arange(cps["experience"].min(), cps["experience"].max() + 1)})
pred = sec1_1_cps_lm.predict(newdata=cps2, what="prediction")
cps2 = pd.concat([cps2, pred.rename(columns={"yhat": "fit", "lower": "lwr", "upper": "upr"})], axis=1)
# sp.qreg results have no predict(): x'b by hand
X = np.column_stack([np.ones(len(cps2)), cps2["experience"], cps2["experience"] ** 2, cps2["education"]])
for tau, r in cps_rq.items():
    cps2[f"tau={tau}"] = X @ r.params.to_numpy()
print(cps2.head())

# Stata: predict, xb / stdf at the same grid
labels = [f"x{int(e)}" for e in cps2["experience"]]
sec1_1_pred_lm = Fit(pd.Series(cps2["fit"].to_numpy(), index=labels),
                     pd.Series(cps2["se"].to_numpy(), index=labels))
sec1_1_pred_rq = scalars(**{f"q{int(t * 100)}_{lab}": cps2.loc[i, f"tau={t}"]
                            for t in taus for i, lab in enumerate(labels)})

# %%
fig, ax = plt.subplots()
ax.scatter(cps["experience"], cps["lwage"], s=6, color="grey")
for tau in taus:
    ax.plot(cps2["experience"], cps2[f"tau={tau}"], color="red")
ax.plot(cps2["experience"], cps2["fit"], color="k")
ax.plot(cps2["experience"], cps2["lwr"], "k--")
ax.plot(cps2["experience"], cps2["upr"], "k--")
ax.set_xlabel("experience")
ax.set_ylabel("log(wage)")
plt.show()

# %% [markdown]
# Not reproduced: the bivariate kernel density estimate
# (`KernSmooth::bkde2D`) behind the book's image plot, a graph only.
