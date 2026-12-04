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
# # Chapter 5 — Maximum Likelihood and Nonlinear Least-Squares Estimation
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 5.9, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The authors' programs are `mma05p1mle.do`, `mma05p2nls.do`,
# `mma05p3nlsbyml.do` and `mma05p4margeffects.do`; the Stata reference run
# is [`stata/ch05.do`](stata/ch05.do).
#
# The data are the book's 10,000 draws (`mma05data.asc`) from an exponential
# distribution with rate $\lambda = \exp(2 - x)$, $x \sim N(1, 1)$, so that
# $E[y|x] = \exp(-2 + x)$.
#
# Original code for this chapter: [`mma05p1mle.do`](original/mma05p1mle.do),
# [`mma05p2nls.do`](original/mma05p2nls.do),
# [`mma05p3nlsbyml.do`](original/mma05p3nlsbyml.do) and
# [`mma05p4margeffects.do`](original/mma05p4margeffects.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read
from mmafit import Fit, scalars

d = read("mma05data.asc", names=["y", "x"])
d["fail"] = 1.0
print(d.describe().T)

# %% [markdown]
# ## Table 5.7 — OLS

# %%
ex5_7_ols = sp.regress("y ~ x", data=d)
ex5_7_ols_robust = sp.regress("y ~ x", data=d, robust="hc1")

# %% [markdown]
# ## Table 5.7 — exponential maximum likelihood
#
# Stata: `stset y` then `streg x, dist(exp) nohr`, the hazard
# $\lambda = \exp(x'\beta)$. `sp.survreg(dist="exponential")` reports the
# accelerated-failure-time form, $\log T = x'\gamma + \varepsilon$; for the
# exponential model $\gamma = -\beta$ exactly, so the signs are flipped below
# (the standard errors are the same). The book's own `ml` program is the same
# likelihood.

# %%
def hazard_form(fit):
    """Exponential AFT coefficients -> proportional-hazard coefficients (x first, as Stata)."""
    b, se = -fit.params, fit.std_errors
    order = [t for t in b.index if t != "_cons"] + ["_cons"]
    return Fit(b[order], se[order], int(fit.nobs))


aft = sp.survreg(data=d, duration="y", event="fail", x=["x"], dist="exponential")
aft_robust = sp.survreg(data=d, duration="y", event="fail", x=["x"], dist="exponential", robust="robust")
ex5_7_ml = hazard_form(aft)
ex5_7_ml_robust = hazard_form(aft_robust)
ex5_7_ml_program = ex5_7_ml
b_ml = ex5_7_ml.params
lam = np.exp(b_ml["_cons"] + b_ml["x"] * d.x)
ex5_7_ml_ll = float(np.sum(np.log(lam) - d.y * lam))
sst = np.mean((d.y - d.y.mean()) ** 2)
ex5_7_ml_r2 = 1 - np.mean((d.y - 1 / lam) ** 2) / sst
print(ex5_7_ml.params.round(4).to_dict(), "log L:", round(ex5_7_ml_ll, 2), "R2:", round(ex5_7_ml_r2, 4))

# %% [markdown]
# ## Table 5.7 — NLS, weighted NLS and feasible generalized NLS
#
# $E[y|x] = \exp(-b_1 - b_2 x)$. Stata: `nl (y = exp(-{b1int} - {b2x}*x))`.
# `sp.nls` has no weights; Stata's `[aweight=w]` is NLS on
# $\sqrt{w}\,y = \sqrt{w}\,f(x, b)$, which is what the weighted fits below
# minimize (the scale of the weights changes neither the estimates nor the
# standard errors).

# %%
f = "exp(-{b1int=1} - {b2x=0}*x)"
ex5_7_nls = sp.nls(f"y ~ {f}", d)
ex5_7_nls_robust = sp.nls(f"y ~ {f}", d, vce="robust")
print(ex5_7_nls.summary())
b1, b2 = ex5_7_nls.params
yhat = np.exp(-b1 - b2 * d.x)
resid = d.y - yhat

# The book's robust standard errors: residual regressed on the derivatives
# d1 = yhat, d2 = x * yhat (coefficients 0 at the NLS solution), robust.
dd = d.assign(residnls=resid, d1=yhat, d2=d.x * yhat)
byhand = sp.regress("residnls ~ d1 + d2 - 1", data=dd, robust="hc1")
# (the coefficients are zero up to the convergence tolerance; compare the SEs)
ex5_7_nls_robust_byhand = scalars(se_d1=byhand.std_errors["d1"], se_d2=byhand.std_errors["d2"])

# Standard errors that use Var[u|x] = exp(x'b)^2, estimated by yhat^2
D = np.column_stack([yhat, d.x * yhat])
DD_inv = np.linalg.inv(D.T @ D)
V_known = DD_inv @ (D.T * yhat.to_numpy() ** 2) @ D @ DD_inv
ex5_7_nls_se_known = scalars(b1=np.sqrt(V_known[0, 0]), b2=np.sqrt(V_known[1, 1]))
ex5_7_nls_ll = float(np.sum(np.log(1 / yhat) - d.y / yhat))
ex5_7_nls_r2 = 1 - np.mean(resid ** 2) / sst


def weighted_nls(w, vce="ols"):
    sw = np.sqrt(w.to_numpy())
    data = d.assign(sw=sw, ysw=d.y * sw)
    return sp.nls(lambda p, z: z["sw"] * np.exp(-p["b1int"] - p["b2x"] * z["x"]), data,
                  start={"b1int": 1.0, "b2x": 0.0}, y="ysw", vce=vce)


ex5_7_wnls = weighted_nls(1 / yhat)
ex5_7_wnls_robust = weighted_nls(1 / yhat, vce="robust")
yhat_w = np.exp(-ex5_7_wnls.params["b1int"] - ex5_7_wnls.params["b2x"] * d.x)
ex5_7_wnls_r2 = 1 - np.mean((d.y - yhat_w) ** 2) / sst
ex5_7_fgnls = weighted_nls(1 / yhat ** 2)
ex5_7_fgnls_robust = weighted_nls(1 / yhat ** 2, vce="robust")
yhat_fg = np.exp(-ex5_7_fgnls.params["b1int"] - ex5_7_fgnls.params["b2x"] * d.x)
ex5_7_fgnls_ll = float(np.sum(np.log(1 / yhat_fg) - d.y / yhat_fg))
ex5_7_fgnls_r2 = 1 - np.mean((d.y - yhat_fg) ** 2) / sst

table57 = pd.DataFrame({
    k: [m.params.iloc[0], m.std_errors.iloc[0], m.params.iloc[1], m.std_errors.iloc[1]]
    for k, m in [("NLS", ex5_7_nls), ("NLS robust", ex5_7_nls_robust), ("WNLS robust", ex5_7_wnls_robust),
                 ("FGNLS robust", ex5_7_fgnls_robust)]}, index=["b1", "se", "b2", "se"])
print(table57.round(4))

# %% [markdown]
# ## 5.9 — NLS as maximum likelihood with normal errors
#
# `ml model lf mlexp (y = x) (sigma:)` maximizes the normal likelihood of
# $y = \exp(-x'\theta) + u$. The estimates of $\theta$ are the NLS ones. The
# `ml` standard errors use the observed Hessian (with the second derivatives
# of the regression function and $\hat\sigma^2 = SSR/N$) rather than the
# Gauss–Newton $J'J$ of `nl`, so they are computed here from the formulas;
# StatsPAI has no general `ml` command.

# %%
X = np.column_stack([d.x, np.ones(len(d))])           # Stata order: x, _cons
theta = np.array([b2, b1])                            # theta = (b2x, b1int)
mu = np.exp(-X @ theta)
e = d.y.to_numpy() - mu
n = len(d)
sigma = np.sqrt(np.mean(e ** 2))
# per-observation score of (theta, sigma) and the observed Hessian
s_theta = -(e * mu)[:, None] * X / sigma ** 2

s_sigma = -1 / sigma + e ** 2 / sigma ** 3
S = np.column_stack([s_theta, s_sigma])
H_tt = -(X.T * (mu ** 2 - e * mu)) @ X / sigma ** 2
H_ts = 2 * (X.T @ (e * mu)) / sigma ** 3
H_ss = n / sigma ** 2 - 3 * np.sum(e ** 2) / sigma ** 4
H = np.block([[H_tt, H_ts[:, None]], [H_ts[None, :], np.array([[H_ss]])]])
V_ml = np.linalg.inv(-H)
V_rob = V_ml @ (S.T @ S) @ V_ml * n / (n - 1)
idx = ["x", "_cons"]
sec5_9_nlsbyml = Fit(pd.Series(theta, index=idx), pd.Series(np.sqrt(np.diag(V_ml))[:2], index=idx), n)
sec5_9_nlsbyml_robust = Fit(pd.Series(theta, index=idx), pd.Series(np.sqrt(np.diag(V_rob))[:2], index=idx), n)
sec5_9_nlsbyml_sigma = sigma
print(pd.DataFrame({"b": theta, "se": sec5_9_nlsbyml.std_errors, "robust se": sec5_9_nlsbyml_robust.std_errors}))

# %% [markdown]
# ## 5.9.4 — marginal effects in the exponential model
#
# $E[y|x] = \exp(-x'\beta)$, so $\partial E[y|x]/\partial x = -\beta_x
# \exp(-x'\beta)$: averaged over the sample (analytical and numerical
# derivative), the average effect of a one-unit change, and the effect at
# the mean of $x$. The delta-method standard errors are those of Stata's
# `margins, dydx(x) predict(mean time)`, here with `sp.nlcom` on the
# exponential fit.

# %%
bc, bx = b_ml["_cons"], b_ml["x"]
ame = np.mean(-bx * np.exp(-bc - bx * d.x))
h = 0.0001 * d.x.std()
ame_nd = np.mean((np.exp(-bc - bx * (d.x + h)) - np.exp(-bc - bx * d.x)) / h)
ame_fd = np.mean(np.exp(-bc - bx * (d.x + 1)) - np.exp(-bc - bx * d.x))
xbar = d.x.mean()
mem = -bx * np.exp(-bc - bx * xbar)
sec5_9_4_me = scalars(ame_analytical=ame, ame_numerical=ame_nd, ame_firstdiff=ame_fd, mem=mem)
print(sec5_9_4_me.params)

# The delta method on the AFT fit (gamma = -beta): dE/dx = gamma_x exp(x'gamma)
mem_d = sp.nlcom(aft, f"_b[x]*exp(_b[_cons] + _b[x]*{float(xbar)!r})")
sec5_9_4_mem_delta = Fit(pd.Series({"x": mem_d["estimate"]}), pd.Series({"x": mem_d["se"]}))
# AME: the gradient of the sample mean, by hand
g = np.exp(aft.params["_cons"] + aft.params["x"] * d.x)
ame_val = np.mean(aft.params["x"] * g)
grad = np.array([np.mean(aft.params["x"] * g),                       # d/d _cons
                 np.mean(g + aft.params["x"] * g * d.x)])              # d/d x
Vaft = aft.vcov().loc[["_cons", "x"], ["_cons", "x"]].to_numpy()
sec5_9_4_ame_delta = Fit(pd.Series({"x": ame_val}), pd.Series({"x": float(np.sqrt(grad @ Vaft @ grad))}))
print("MEM", sec5_9_4_mem_delta.params["x"], sec5_9_4_mem_delta.std_errors["x"],
      "AME", ame_val, sec5_9_4_ame_delta.std_errors["x"])
