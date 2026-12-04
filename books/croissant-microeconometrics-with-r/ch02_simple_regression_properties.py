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
# # Chapter 2 — Statistical properties of the simple linear estimator
#
# Croissant, *Microeconometrics with R* (2025), Chapter 2, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(sr ~ h)`, `sigma()`, `vcov()`, `stder()` | `sp.regress`, `.vcov`, `.std_errors` | `regress`, `e(rmse)` |
# | `lm(sr ~ h - 1)` | `sp.regress("sr ~ h - 1")` | `regress sr h, noconstant` |
# | `confint(pxt, level = 0.9)` | `.conf_int(alpha=0.1)` | `regress, level(90)` |
# | delta method by hand | `sp.nlcom` | `nlcom` |
# | `predict(interval = "confidence" / "prediction")` | `.predict(newdata=..., what="ci")` and the forecast standard error from `.vcov` | `predict, stdp` / `stdf` |
#
# Not compared: the simulations of Section 2.1–2.2 (R's random draws of the
# sampling distribution of the slope; no estimator beyond the hand formula
# of Chapter 1), the figures, and `qnorm` / `pnorm` / `qt` lookups.
#
# Original code for this chapter:
# [`simple_regression_properties.qmd`](original/chapters/simple_regression_properties.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from mx_data import read_data
from mxfit import Fit, scalars, lc, vec, resid, vc

prtime = read_data("price_time")
prtime.columns = ["town", "qr", "qa", "pr", "pa", "tr", "ta"]
prtime["sr"] = prtime.qr / (prtime.qr + prtime.qa)
prtime["h"] = (prtime.pa - prtime.pr) / ((prtime.tr - prtime.ta) / 60)
prtime = prtime[prtime.sr < 0.75].reset_index(drop=True)

# %% [markdown]
# ## 2.1 Exact properties: the standard errors
#
# The residual standard error `sigma(pxt)` and the standard errors of the
# coefficients, by hand and from the fit.

# %%
pxt = sp.regress("sr ~ h", data=prtime)
print(pxt.summary())
x = prtime.h.to_numpy()
N = len(x)
bx = x.mean()
sx = np.sqrt(np.mean((x - bx) ** 2))
SSR = float((resid(pxt) ** 2).sum())
seps = np.sqrt(SSR / (N - 2))
ex2_1_sigma = scalars(s=seps, df=pxt.df_resid, n=pxt.nobs)
ex2_1_byhand = scalars(salpha=np.sqrt(bx ** 2 + sx ** 2) * seps / (np.sqrt(N) * sx),
                       sbeta=seps / (np.sqrt(N) * sx))
ex2_1_lm = pxt
ex2_1_vcov = vec(vc(pxt)[np.tril_indices(2)], "v")

# %% [markdown]
# ### Model without intercept
#
# R: `lm(sr ~ h - 1, prtime)`. The book compares its slope with the mean
# of the individual slopes `sr / h`.

# %%
ex2_1_noint = sp.regress("sr ~ h - 1", data=prtime)
print(ex2_1_noint.summary())
slope = (prtime.sr / prtime.h).mean()
resid = prtime.sr - slope * prtime.h
s_e = np.sqrt((resid ** 2).sum() / 8)
H = 9 / (1 / prtime.h ** 2).sum()
ex2_1_indslopes = scalars(slope=slope, seps=s_e, H=H, A=(prtime.h ** 2).sum() / 9,
                          sdtilde=s_e / np.sqrt(N) / np.sqrt(H))

# %% [markdown]
# ## 2.3 Confidence interval and tests
#
# `confint(pxt, level = 0.9)`; Stata `regress sr h, level(90)`.

# %%
ci90 = pxt.conf_int(alpha=0.10)
ex2_3_confint = scalars(lo_cons=ci90.iloc[0, 0], hi_cons=ci90.iloc[0, 1],
                        lo_h=ci90.iloc[1, 0], hi_h=ci90.iloc[1, 1])
ci90

# %% [markdown]
# The structural parameters `a = - alpha / beta`, `b = (1 - alpha) / beta`
# and their standard errors: the book's delta-method formula and
# `sp.nlcom`, then the 95% intervals with the Student critical value.

# %%
ha, hb = pxt.params["Intercept"], pxt.params["h"]
hs = np.sqrt(SSR / (N - 2))
ab = np.array([-ha / hb, (1 - ha) / hb])
sab = hs / sx / np.sqrt(N) / hb * np.sqrt(np.array([sx ** 2 + (bx + ha / hb) ** 2,
                                                    sx ** 2 + (bx - (1 - ha) / hb) ** 2]))
ex2_3_delta_byhand = scalars(a=ab[0], b=ab[1], sa=abs(sab[0]), sb=abs(sab[1]))
ex2_3_a = lc(sp.nlcom(pxt, "-_b[Intercept]/_b[h]"))
ex2_3_b = lc(sp.nlcom(pxt, "(1 - _b[Intercept])/_b[h]"))
cv = stats.t.ppf(0.975, pxt.df_resid)
ex2_3_ci_ab = scalars(a_lo=ab[0] - cv * abs(sab[0]), a_hi=ab[0] + cv * abs(sab[0]),
                      b_lo=ab[1] - cv * abs(sab[1]), b_hi=ab[1] + cv * abs(sab[1]))
ex2_3_ci_ab.params

# %% [markdown]
# Confidence interval of the conditional mean and prediction interval of
# `y`, first three towns, then for Bordeaux and a simulated Bordeaux with a
# faster train (`predict(pxt, new = bordeaux, interval = "confidence")`).
# The standard error of the fitted value is `sqrt(x' V x)`; for a new
# observation `sigma^2` is added.

# %%
V = vc(pxt)
tcv = stats.t.ppf(0.975, pxt.df_resid)


def intervals(h):
    X = np.column_stack([np.ones(len(h)), h])
    fit = X @ pxt.params.to_numpy()
    se_m = np.sqrt(np.einsum("ij,jk,ik->i", X, V, X))
    se_f = np.sqrt(se_m ** 2 + hs ** 2)
    return fit, se_m, se_f


fit, se_m, se_f = intervals(prtime.h.to_numpy()[:3])
ex2_3_predict = scalars(**{f"{k}{i + 1}": v for i in range(3) for k, v in
                           (("fit", fit[i]), ("lowhy", fit[i] - tcv * se_m[i]),
                            ("uphy", fit[i] + tcv * se_m[i]), ("lowy", fit[i] - tcv * se_f[i]),
                            ("upy", fit[i] + tcv * se_f[i]))})

bordeaux = prtime.loc[prtime.town == "Bordeaux", ["town", "pr", "pa", "tr", "ta"]]
bordeaux = pd.concat([bordeaux, pd.DataFrame({"town": ["BordeauxSim"], "pr": [75.0],
                                              "pa": [82.6], "tr": [180.0], "ta": [165.0]})])
bordeaux["h"] = (bordeaux.pa - bordeaux.pr) / ((bordeaux.tr - bordeaux.ta) / 60)
fit, se_m, _ = intervals(bordeaux.h.to_numpy())
ex2_3_bordeaux = scalars(fit1=fit[0], lwr1=fit[0] - tcv * se_m[0], upr1=fit[0] + tcv * se_m[0],
                         fit2=fit[1], lwr2=fit[1] - tcv * se_m[1], upr2=fit[1] + tcv * se_m[1])
ex2_3_bordeaux.params
