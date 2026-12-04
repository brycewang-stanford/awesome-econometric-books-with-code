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
# # Chapter 10 — Binomial models
#
# Croissant, *Microeconometrics with R* (2025), Chapter 10, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `micsr::binomreg(link = "identity")` | `sp.regress` | `regress` |
# | `binomreg(link = "probit" / "logit")`, `glm(family = binomial)` | `sp.probit`, `sp.logit` | `probit`, `logit` |
# | `vcov(type = "info" / "hessian" / "opg")`, `vcovHC()` | numpy from the scores | Mata, `vce(opg)`, `vce(robust)` |
# | `rsq()` (pseudo-$R^2$) | numpy | Mata |
# | `lrtest()`, `waldtest()`, `linearHypothesis()`, `scoretest()` | `sp.lrtest`, `sp.test`, numpy | `lrtest`, `test`, Mata |
# | `micsr::cmtest(test = "normality" / "heterosc")` | `sp.cmtest` | Mata (no Stata command) |
# | `binomreg(method = "minchisq" / "ml" / "twosteps")` | `sp.ivprobit(method = "twostep" / "mle")`, control function | `ivprobit, twostep` / `ivprobit` / control function |
# | `micsr::ordreg()`, `MASS::polr()` | `sp.ologit` | `ologit` |
#
# `binomreg()` reports standard errors from the expected information
# matrix; `sp.probit` and Stata's `probit` use the observed Hessian
# (identical for the logit). Both are compared in §10.4, and the Wald
# tests below use the Hessian on both sides. Not compared: the
# illustrations of `glm` residuals and `predict()`,
# `DescTools::PseudoR2()`, `cmtest(test = "reset")` (`sp.cmtest` has
# no RESET form) and `endogtest()`. The ordered models
# use the derived columns (`dindx`, `rhs1`, `catchup`, `dum_*`, ...) that
# ship with `fin_reform`.
#
# Original code for this chapter:
# [`binomial.qmd`](original/chapters/binomial.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from mx_data import read_data
from mxfit import Fit, scalars, resid, fitted, vc, dummies, with_se, subset

# %% [markdown]
# ## 10.2 Linear probability, probit and logit
#
# Mode choice between car and transit (`mode_choice`): the generalized
# cost combines time (valued at \$8 an hour) and money cost.

# %%
mc = read_data("mode_choice")
mc["ivtime"], mc["ovtime"], mc["cost"] = mc.ivtime / 60, mc.ovtime / 60, mc.cost / 100 * 8.42
mc["gcost"] = (mc.ivtime + mc.ovtime) * 8 + mc.cost
sec10_2_lp_m = sp.regress("mode ~ gcost", data=mc)
pt_m = sp.probit("mode ~ gcost", data=mc)
lt_m = sp.logit("mode ~ gcost", data=mc)
sec10_2_pt_m, sec10_2_lt_m = pt_m, lt_m
sec10_2_mef = scalars(lp=sec10_2_lp_m.params["gcost"], pt=pt_m.params["gcost"] * 0.4,
                      lt=lt_m.params["gcost"] * 0.25)

# %% [markdown]
# Racial discrimination on Airbnb (`airbnb`): acceptance on the guest's
# race, log price and city, by the three models.

# %%
ab = read_data("airbnb").dropna(subset=["price", "city"])
ab["acc"] = (ab.acceptance == "yes").astype(float)
ab["lprice"] = np.log(ab.price)
xa = dummies(ab, "guest_race") + ["lprice"] + dummies(ab, "city")
fa = "acc ~ " + " + ".join(xa)
sec10_2_lp_a = sp.regress(fa, data=ab)
sec10_2_pt_a = sp.probit(fa, data=ab)
sec10_2_lt_a = sp.logit(fa, data=ab)
sec10_2_pt_a.params

# %% [markdown]
# ## 10.3 The logit with `glm()`: deviance and null deviance

# %%
ll_lt = lt_m.diagnostics.get("Log-likelihood", None)
ll0 = sp.logit("mode ~ 1", data=mc.assign(one=1.0)) if False else None
y = mc["mode"].to_numpy()
p_ = fitted(lt_m)
ll_m = np.sum(y * np.log(p_) + (1 - y) * np.log(1 - p_))
yb = y.mean()
ll_0 = len(y) * (yb * np.log(yb) + (1 - yb) * np.log(1 - yb))
sec10_3_deviance = scalars(deviance=-2 * ll_m, null_deviance=-2 * ll_0)
sec10_3_deviance.params

# %% [markdown]
# ## 10.4 Estimation and inference
#
# Unconstrained (cost and the two times) and constrained (generalized
# cost) logit and probit models.

# %%
lgt_u = sp.logit("mode ~ cost + ivtime + ovtime", data=mc)
lgt_c = lt_m
pbt_u = sp.probit("mode ~ cost + ivtime + ovtime", data=mc)
pbt_c = pt_m
sec10_4_lgt_unconst, sec10_4_pbt_unconst = lgt_u, pbt_u

# %% [markdown]
# Four estimators of the probit's standard errors: the expected
# information (`binomreg`'s default), the Hessian, the outer product of
# the gradient and the sandwich (HC0).

# %%
X = np.column_stack([np.ones(len(mc)), mc.cost, mc.ivtime, mc.ovtime])
names = ["Intercept", "cost", "ivtime", "ovtime"]
b = pbt_u.params[names].to_numpy()
xb = X @ b
q = 2 * y - 1
lam = q * stats.norm.pdf(xb) / stats.norm.cdf(q * xb)
G = lam[:, None] * X
H = -(X * (lam * (lam + xb))[:, None]).T @ X
I_ = (X * (stats.norm.pdf(xb) ** 2 / (stats.norm.cdf(xb) * stats.norm.cdf(-xb)))[:, None]).T @ X
V_i, V_h, V_g = np.linalg.inv(I_), np.linalg.inv(-H), np.linalg.inv(G.T @ G)
V_s = V_h @ (G.T @ G) @ V_h
mk = lambda V: Fit(pd.Series(b, index=names), pd.Series(np.sqrt(np.diag(V)), index=names), len(y))
sec10_4_se_info, sec10_4_se_hessian, sec10_4_se_opg, sec10_4_se_sandwich = mk(V_i), mk(V_h), mk(V_g), mk(V_s)

# %% [markdown]
# Log-likelihoods, AIC and the pseudo-$R^2$ of `micsr::rsq()`, with the
# Wald and likelihood-ratio statistics of the hypothesis that all the
# slopes are zero.

# %%
pu = fitted(pbt_u)
llu = np.sum(y * np.log(pu) + (1 - y) * np.log(1 - pu))
N = len(y)
LR = 2 * (llu - ll_0)
W = float(b[1:] @ np.linalg.solve(V_h[1:, 1:], b[1:]))
ESS, TSS, RSS = np.sum((pu - yb) ** 2), np.sum((y - yb) ** 2), np.sum((y - pu) ** 2)
ESSl = np.sum((xb - xb.mean()) ** 2)
sec10_4_fit = scalars(lnl=llu, lnl0=ll_0, aic=-2 * llu + 2 * 4, mcfadden=1 - llu / ll_0,
                      cox_snell=1 - np.exp(-LR / N), estrella=1 - (llu / ll_0) ** (-2 / N * ll_0),
                      cor=np.sum((pu - yb) * (y - yb)) ** 2 / ESS / TSS, ess=ESS / TSS, rss=1 - RSS / TSS,
                      tjur=(ESS / TSS + 1 - RSS / TSS) / 2, mckel_zavo=ESSl / (ESSl + N),
                      wald=W / (N + W), lr=1 - np.exp(-LR / N))
sec10_4_fit.params

# %% [markdown]
# Tests of the constraint that the times are valued at \$8 an hour:
# likelihood ratio, Wald on the model with `gcost`, `ivtime` and
# `ovtime` (the two time coefficients are zero), Wald on the unconstrained
# model ($\beta_{iv} = \beta_{ov} = 8 \beta_{cost}$), and the score test at
# the constrained estimates (expected information).

# %%
pbt_u2 = sp.probit("mode ~ gcost + ivtime + ovtime", data=mc)
X2 = np.column_stack([np.ones(N), mc.gcost, mc.ivtime, mc.ovtime])
bc = np.r_[pbt_c.params[["Intercept", "gcost"]].to_numpy(), 0, 0]
xbc = X2 @ bc
g = X2.T @ (q * stats.norm.pdf(xbc) / stats.norm.cdf(q * xbc))
Ic = (X2 * (stats.norm.pdf(xbc) ** 2 / (stats.norm.cdf(xbc) * stats.norm.cdf(-xbc)))[:, None]).T @ X2
sec10_4_tests = scalars(lr=sp.lrtest(pbt_c, pbt_u).chi2,
                        wald_u2=sp.test(pbt_u2, ["ivtime = 0", "ovtime = 0"])["chi2"],
                        wald_lh=sp.test(pbt_u, ["ivtime = 8 * cost", "ovtime = 8 * cost"])["chi2"],
                        score=float(g @ np.linalg.solve(Ic, g)))
sec10_4_tests.params

# %% [markdown]
# Conditional moment tests (`cmtest()`) of the unconstrained probit:
# normality (the third and fourth moments of the latent error) and
# homoskedasticity, both in the Hessian form. Stata has no command for
# them; the do-file computes them in Mata.

# %%
sec10_4_cmtest = scalars(norm=sp.cmtest(pbt_u, test="normality")["statistic"],
                         het=sp.cmtest(pbt_u, test="heterosc")["statistic"])
sec10_4_cmtest.params

# %% [markdown]
# ## 10.5 Endogeneity: federal-derivative use by banks
#
# `federiv`: the equity ratio, bonus and option value are endogenous,
# with six instruments. Newey's minimum $\chi^2$ estimator
# (`method = "minchisq"`, Stata's `ivprobit, twostep`), maximum
# likelihood, and the two-step control-function estimator with the Wald
# test that the three residuals' coefficients are zero.

# %%
fd = read_data("federiv")
ex = ["ltass", "linsown", "linstown", "roe", "mktbk", "perfor", "dealdum", "div"] + dummies(fd, "year")
en = ["eqrat", "optval", "bonus"]
ins = ["no_emp", "no_subs", "no_off", "ceo_age", "gap", "cfa"]
fd = fd.dropna(subset=["federiv"] + ex + en + ins).reset_index(drop=True)
sec10_5_minchisq = sp.ivprobit(fd, "federiv", x=ex, endog=en, instruments=ins, method="twostep")
ml = sp.ivprobit(fd, "federiv", x=ex, endog=en, instruments=ins, method="mle")
sec10_5_ml = subset(ml, [t for t in ml.params.index if t.startswith("federiv:")])  # the outcome equation
for v in en:
    fd["rho_" + v] = resid(sp.regress(f"{v} ~ " + " + ".join(ex + ins), data=fd))
cf = sp.probit("federiv ~ " + " + ".join(en + ex + ["rho_" + v for v in en]), data=fd)
sec10_5_twosteps = cf
sec10_5_exog = scalars(wald=sp.test(cf, [f"rho_{v} = 0" for v in en])["chi2"])
print(sec10_5_minchisq.summary())

# %% [markdown]
# ## 10.6 Ordered models: financial reforms
#
# The change of the financial liberalization index (`fin_reform`), an
# ordered logit with the catch-up variables, then with crises, recession
# and inflation, then with political variables.

# %%
fr = read_data("fin_reform")
x1 = ["rhs1", "catchup"]
x2 = x1 + ["dum_bop", "dum_bank", "recession", "hinfl"]
x3 = x2 + ["dum_1yofc", "imf", "usint"] + dummies(fr, "pol") + ["open"]
for k, xs in ((1, x1), (2, x2), (3, x3)):
    d = fr.dropna(subset=["dindx"] + xs)
    globals()[f"sec10_6_mod{k}"] = sp.ologit("dindx ~ " + " + ".join(xs), data=d)
print(sec10_6_mod3.summary())

# %%
PARITY_NOTES = {
    "sec10_5_ml": "sp.ivprobit(method='mle') stops at a slightly different point of the joint "
    "likelihood than Stata's ivprobit: coefficients agree to 8e-5 relative, standard errors to "
    "1.5e-4 (convergence tolerance; the minimum-chi2 and control-function estimators match exactly)",
}
