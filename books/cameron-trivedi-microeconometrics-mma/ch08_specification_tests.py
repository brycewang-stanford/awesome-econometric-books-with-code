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
# # Chapter 8 — Specification Tests and Model Selection
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Chapter 8, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The authors' programs are `mma08p1cmtests.do`, `mma08p2nonnested.do` and
# `mma08p3diagnostics.do`; the Stata reference run is
# [`stata/ch08.do`](stata/ch08.do). All three use generated Poisson data
# (the book's ASCII files).
#
# Original code for this chapter:
# [`mma08p1cmtests.do`](original/mma08p1cmtests.do),
# [`mma08p2nonnested.do`](original/mma08p2nonnested.do) and
# [`mma08p3diagnostics.do`](original/mma08p3diagnostics.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.special import gammaln
from mma_data import read
from mmafit import scalars


def n_uncentered_r2(columns: pd.DataFrame) -> float:
    """N times the uncentered R2 of a regression of 1 on ``columns`` (= N - SSR)."""
    names = list(columns.columns)
    fit = sp.regress("one ~ " + " + ".join(names) + " - 1", data=columns.assign(one=1.0))
    return len(columns) - float(np.sum(fit.residuals() ** 2))


# %% [markdown]
# ## 8.2.6 Table 8.1 — conditional moment tests of the Poisson model
#
# Each test is $N$ times the uncentered $R^2$ of the regression of 1 on the
# moment conditions and the scores $(y - \hat\mu)x$: (A) the score of an
# omitted $x^2$, (B) and (C) equidispersion $E[(y-\mu)^2 - \mu] = 0$ in two
# forms, (D) C with a quadratic, (E) the frequencies of 0, 1 and 2. The
# versions without the scores ignore the estimation of $\beta$.

# %%
cm = read("mma08p1cmtests.asc", names=["y", "x2"])
sec8_2_poisson = sp.poisson("y ~ x2", data=cm)
yhat = np.asarray(sec8_2_poisson.predict(cm))
y, x2 = cm.y.to_numpy(), cm.x2.to_numpy()
u = y - yhat
scores = pd.DataFrame({"s1": u, "s2": u * x2})
m = pd.DataFrame({
    "mA": u * x2 ** 2,
    "mB1": u ** 2 - yhat, "mB2": (u ** 2 - yhat) * x2,
    "mC1": u ** 2 - y, "mC2": (u ** 2 - y) * x2, "mD3": (u ** 2 - y) * x2 ** 2,
    "mE1": (y == 0) - np.exp(-yhat), "mE2": (y == 1) - np.exp(-yhat) * yhat,
    "mE3": (y == 2) - np.exp(-yhat) * yhat ** 2 / 2})
sets = {"A": ["mA"], "B": ["mB1", "mB2"], "C": ["mC1", "mC2"], "D": ["mC1", "mC2", "mD3"],
        "E": ["mE1", "mE2", "mE3"]}
for t, cols in sets.items():
    globals()[f"sec8_2_cm_{t}"] = n_uncentered_r2(pd.concat([m[cols], scores], axis=1))
    globals()[f"sec8_2_cm_{t}_noscores"] = n_uncentered_r2(m[cols])
print(pd.DataFrame({t: [globals()[f"sec8_2_cm_{t}"], globals()[f"sec8_2_cm_{t}_noscores"]] for t in sets},
                   index=["with scores", "without scores"]).round(3))

# %% [markdown]
# ## 8.5.3 — nonnested Poisson models
#
# Model 1 has $x_2$, model 2 has $x_3$ and $x_3^2$. Information criteria,
# Vuong's test (`sp.vuong`) and the eigenvalues of the matrix $W$ whose
# weighted $\chi^2$ distribution gives the critical values of the general
# test when the models may overlap.

# %%
nn = read("mma08p2nonnested.asc", names=["y", "x2", "x3", "x2sq", "x3sq"])
sec8_5_model1 = sp.poisson("y ~ x2", data=nn)
sec8_5_model2 = sp.poisson("y ~ x3 + x3sq", data=nn)
n = len(nn)
for j, mod in [(1, sec8_5_model1), (2, sec8_5_model2)]:
    ll, k = mod.model_info["ll"], len(mod.params)
    globals()[f"sec8_5_ic{j}"] = scalars(aic=-2 * ll + 2 * k, bic=-2 * ll + np.log(n) * k,
                                         caic=-2 * ll + (1 + np.log(n)) * k)
vu = sp.vuong(sec8_5_model1, sec8_5_model2, ddof=0)     # the variance divided by N, as the book
print(vu)

yf = np.asarray(sec8_5_model1.predict(nn))
yg = np.asarray(sec8_5_model2.predict(nn))
lnratio = (-yf + nn.y * np.log(yf)) - (-yg + nn.y * np.log(yg))
LR = sec8_5_model1.model_info["ll"] - sec8_5_model2.model_info["ll"]
whatsq = np.mean(lnratio ** 2) - (LR / n) ** 2
sec8_5_vuong = scalars(LR=LR, Nwhatsq=n * whatsq, TLR=vu["statistic"])

# W = [Bf Af^-1, Bfg Ag^-1; Bfg' Af^-1, Bg Ag^-1], A the information matrix
# (inverse of the default covariance), B the outer product of the scores
Xf = np.column_stack([np.ones(n), nn.x2])
Xg = np.column_stack([np.ones(n), nn.x3, nn.x3sq])
Sf = Xf * (nn.y.to_numpy() - yf)[:, None]
Sg = Xg * (nn.y.to_numpy() - yg)[:, None]
Vf = sec8_5_model1.vcov().to_numpy()
Vg = sec8_5_model2.vcov().to_numpy()
W = np.block([[Sf.T @ Sf @ Vf, Sf.T @ Sg @ Vg], [Sg.T @ Sf @ Vf, Sg.T @ Sg @ Vg]])
ev = np.sort(np.linalg.eigvals(W).real)[::-1]
sec8_5_eigen = scalars(**{f"l{j + 1}": v for j, v in enumerate(ev)})
print("LR", round(LR, 4), "N w^2", round(n * whatsq, 4), "Vuong", round(vu["statistic"], 4))
print("eigenvalues of W:", ev.round(4))

# %% [markdown]
# ## 8.7.3 — R-squared measures and residuals for the Poisson model

# %%
dg = read("mma08p3diagnostics.asc", names=["y", "x2", "x3"])
dg["x3sq"] = dg.x3 ** 2
sec8_7_poisson = sp.poisson("y ~ x3 + x3sq", data=dg)
mi = sec8_7_poisson.model_info
yh = np.asarray(sec8_7_poisson.predict(dg))
yv = dg.y.to_numpy()
ybar = yv.mean()
tss, ess, rss = np.mean((yv - ybar) ** 2), np.mean((yh - ybar) ** 2), np.mean((yv - yh) ** 2)
wtss, wrss = np.mean((yv - ybar) ** 2 / yh), np.mean((yv - yh) ** 2 / yh)
ylny = np.where(yv > 0, yv * np.log(np.where(yv > 0, yv, 1)), 0)
llmax = np.sum(-yv + ylny - gammaln(yv + 1))
sec8_7_rsq = scalars(res=1 - rss / tss, exp=ess / tss, cor=np.corrcoef(yv, yh)[0, 1] ** 2, wrss=1 - wrss / wtss,
                     rg=(mi["ll"] - mi["ll_null"]) / (llmax - mi["ll_null"]), q=1 - mi["ll"] / mi["ll_null"],
                     # (as in the do-file: the mean squared residual over N - k)
                     sereg=np.sqrt(rss / (len(yv) - len(sec8_7_poisson.params))))
print(sec8_7_rsq.params.round(4))

res = pd.DataFrame({"raw": yv - yh, "pearson": (yv - yh) / np.sqrt(yh),
                    "deviance": np.sign(yv - yh) * np.sqrt(2 * (-yv + ylny) - 2 * (-yh + yv * np.log(yh)))})
for v in res:
    stats_v = dict(mean=res[v].mean(), sd=res[v].std(ddof=1), min=res[v].min(), max=res[v].max())
    if v == "raw":
        stats_v.pop("mean")          # zero up to rounding (the Poisson first-order condition)
    globals()[f"sec8_7_resid_{v}"] = scalars(**stats_v)
c = res.corr()
sec8_7_resid_corr = scalars(raw_pearson=c.loc["pearson", "raw"], raw_deviance=c.loc["deviance", "raw"],
                            pearson_deviance=c.loc["deviance", "pearson"])
print(res.describe().T.round(4))

# %%
PARITY_NOTES = {
    "sec8_5_vuong": "StatsPAI option: ddof=0 divides the variance of the log-likelihood ratios by N, as the book and "
                    "the do-file; the default divides by N - 1 and gives TLR = -0.8783 instead of -0.8828",
}
