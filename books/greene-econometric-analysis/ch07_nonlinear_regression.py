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
# # Chapter 7 — Nonlinear, semiparametric and nonparametric regression
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# Greene publishes no code for this chapter. The examples use the
# chapter's data tables (and the macro data of Table F5.2) with the
# standard model for each application; the ids number the examples of
# this port, not Greene's example numbers.
#
# | Stata | StatsPAI |
# |---|---|
# | `nl (y = {a} + {b}*x^{g})` | `sp.nls("y ~ {a} + {b}*x^{g}", data=df, start=...)` |
# | `boxcox y x` | `sp.boxcox("y ~ x", data=df)` |
# | `qreg y x, quantile(.25)` | `sp.qreg(df, "y ~ x", quantile=0.25)` |
# | `kdensity x, at() bwidth() kernel(gaussian)` | `sp.kdensity(df, "x", bandwidth=h, grid=...)` |
# | `lpoly y x, at() bwidth() degree(1)` | `sp.lpoly(df, "y", "x", bandwidth=h, grid=...)` |
# | `mlexp (ln(1/y + {theta}) - ...)` | `sp.mle(loglik, start)` |
#
# **Not covered.** Plots of the kernel and local regression fits are not
# drawn.
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from gr_data import read
from grfit import named, scalars

# %% [markdown]
# ## 7.1 — A nonlinear consumption function (Table F5.2)
#
# C = α + β Y^γ, real consumption on real disposable income, 1950–2000, by
# nonlinear least squares from the linear fit's start (γ = 1). Stata:
# `nl (REALCONS = {a} + {b}*REALDPI^{g}), initial(...)`.

# %%
macro = read("F5.2")
lin = sp.regress("REALCONS ~ REALDPI", data=macro)
start = {"a": float(lin.params["Intercept"]), "b": float(lin.params["REALDPI"]), "g": 1.0}
sec7_1 = sp.nls("REALCONS ~ {a} + {b}*REALDPI^{g}", data=macro, start=start)
print(sec7_1.summary())

# %% [markdown]
# ## 7.2 — Box–Cox transformation of the consumption function
#
# The Box–Cox transformation of the dependent variable, λ by maximum
# likelihood. Stata: `boxcox REALCONS REALDPI` (left-hand side only).

# %%
bc = sp.boxcox("REALCONS ~ REALDPI", data=macro)
sec7_2 = scalars(lam=bc.lambda_, loglik=bc.loglik)
print(bc)

# %% [markdown]
# ## 7.3 — CES and generalized production functions, transportation equipment (Table F7.2)
#
# Per-firm value added, capital and labour by state: ln(V/N) =
# β₀ + (ν/ρ) ln[δ (K/N)^ρ + (1 − δ)(L/N)^ρ] by nonlinear least squares, and
# the Cobb–Douglas function it nests. Stata: `nl`, `regress`. Then
# Zellner and Revankar's generalized production function by maximum
# likelihood (`mlexp`).

# %%
tr = read("F7.2")
tr["lnv"] = np.log(tr["VALUEADD"] / tr["NFIRM"])
tr["k"] = tr["CAPITAL"] / tr["NFIRM"]
tr["l"] = tr["LABOR"] / tr["NFIRM"]
tr["lnk"], tr["lnl"] = np.log(tr["k"]), np.log(tr["l"])
sec7_3_cd = sp.regress("lnv ~ lnk + lnl", data=tr)
ces = sp.nls("lnv ~ {b0} + ({nu}/{rho})*ln({d}*k^{rho} + (1-{d})*l^{rho})", data=tr,
             start={"b0": 1.0, "nu": 1.0, "rho": -0.5, "d": 0.5})
# named as Stata's nl names them (tools/compare.py would set a term called rho aside)
sec7_3_ces = named(ces, {p: f"{p}__cons" for p in ["b0", "nu", "rho", "d"]})
print(sec7_3_cd.params, ces.summary(), sep="\n\n")

# %% [markdown]
# Zellner and Revankar's generalized production function on the same data,
# ln y + θy = β₁ + β₂ ln k + β₃ ln l + ε (y = V/N), by maximum likelihood.
# The transformation of y brings the Jacobian 1/y + θ into each
# observation's log likelihood:
#
# ln(1/y + θ) − ½ ln 2π − ln σ − ½ [(ln y + θy − β₁ − β₂ ln k − β₃ ln l)/σ]².
#
# `sp.mle` (StatsPAI 1.48.0) maximises it from θ = 0, the Cobb–Douglas
# coefficients and ln σ = 0. Stata: the same expression in `mlexp`.

# %%
y_zr = (tr["VALUEADD"] / tr["NFIRM"]).to_numpy(float)
Z_zr = np.column_stack([np.ones(len(tr)), tr["lnk"], tr["lnl"]])


def zr_loglik(t, data=None):
    theta, lnsigma = t[0], t[1]
    e = (np.log(y_zr) + theta * y_zr - Z_zr @ t[2:]) / np.exp(lnsigma)
    return np.log(1 / y_zr + theta) - 0.5 * np.log(2 * np.pi) - lnsigma - 0.5 * e**2


b_cd = sec7_3_cd.params
zr = sp.mle(zr_loglik, {"theta": 0.0, "lnsigma": 0.0, "b1": b_cd["Intercept"],
                        "b2": b_cd["lnk"], "b3": b_cd["lnl"]})
# named as Stata's mlexp names them (tools/compare.py would set lnsigma aside)
sec7_3_zr = named(zr, {p: f"{p}__cons" for p in ["theta", "lnsigma", "b1", "b2", "b3"]})
print(zr.summary())

# %% [markdown]
# ## 7.4 — An exponential regression for household income (Table F7.1)
#
# E[income | x] = exp(x'β) by nonlinear least squares, German health care
# data, 1988 wave, on age, education, female and children in the
# household. Stata: `nl (HHNINC = exp({b0} + {b1}*AGE + ...))`.

# %%
gh = read("F7.1")
g88 = gh[(gh["YEAR"] == 1988) & (gh["HHNINC"] > 0)].copy()
lnfit = sp.regress("np.log(HHNINC) ~ AGE + EDUC + FEMALE + HHKIDS", data=g88)
s = lnfit.params
sec7_4 = sp.nls("HHNINC ~ exp({b0} + {b1}*AGE + {b2}*EDUC + {b3}*FEMALE + {b4}*HHKIDS)", data=g88,
                start=dict(zip(["b0", "b1", "b2", "b3", "b4"], s.to_numpy())))
print(sec7_4.summary())

# %% [markdown]
# ## 7.5 — Quantile regressions of credit card spending (Table F7.3)
#
# ln spending of the 10,499 card holders with spending on ln income, age,
# dependents and home ownership at the quantiles .1, .25, .5, .75 and .9.
# Standard errors as Stata's `qreg` default (`vce(iid)`, Hall–Sheather
# bandwidth). Stata: `qreg LOGSPEND lninc AGE ADEPCNT OWNRENT, quantile(.25)`.

# %%
cc = read("F7.3")
cc = cc[cc["SPENDING"].notna()].copy()
cc["lninc"] = np.log(cc["INCOME"])
qf = "LOGSPEND ~ lninc + AGE + ADEPCNT + OWNRENT"
sec7_5_q10 = sp.qreg(cc, qf, quantile=0.10)
sec7_5_q25 = sp.qreg(cc, qf, quantile=0.25)
sec7_5_q50 = sp.qreg(cc, qf, quantile=0.50)
sec7_5_q75 = sp.qreg(cc, qf, quantile=0.75)
sec7_5_q90 = sp.qreg(cc, qf, quantile=0.90)
sec7_5_ols = sp.regress(qf, data=cc)
for r in (sec7_5_q10, sec7_5_q50, sec7_5_q90):
    print(r.params.round(4).to_dict())

# %% [markdown]
# ## 7.6 — Kernel density and local linear regression
#
# The density of ln income of the card holders (Gaussian kernel, bandwidth
# 0.2) and the local linear regression of ln spending on ln income
# (Epanechnikov kernel, bandwidth 0.3), at ln income 7, 7.5, 8 and 8.5.
# Stata: `kdensity lninc, at(g) kernel(gaussian) bwidth(.2)`,
# `lpoly LOGSPEND lninc, at(g) kernel(epan2) bwidth(.3) degree(1)`.

# %%
grid = np.array([7.0, 7.5, 8.0, 8.5])
kd = sp.kdensity(cc, "lninc", bandwidth=0.2, kernel="gaussian", grid=grid)
sec7_6_kdens = scalars(**{f"at{j + 1}": v for j, v in enumerate(kd.density)})
lp = sp.lpoly(cc, "LOGSPEND", "lninc", bandwidth=0.3, degree=1, kernel="epanechnikov", grid=grid)
sec7_6_lpoly = scalars(**{f"at{j + 1}": v for j, v in enumerate(lp.fitted)})
print(sec7_6_kdens, sec7_6_lpoly, sep="\n\n")
