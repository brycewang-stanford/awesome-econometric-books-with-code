# %% [markdown]
# # Chapter 11 — Redesigning
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 11. Stata reference: [`stata/ch11.do`](stata/ch11.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `prop.test(table(Y), p = 0.5)` | `sp.prtest(d, "Y", p=0.5)` | `prtest Y == 0.5` |
# | `lm_robust(Y ~ Z)` (HC2) | `sp.regress("Y ~ Z", vce="hc2")` | `regress Y Z, vce(hc2)` |
# | `lm(Y ~ poly(X, k))`, `predict()` | `sp.regress` on X, X², …, Xᵏ; prediction from the coefficients | `regress Y X X2 …`, `predict` |
# | `glm(..., binomial("logit"))` + `margins()` | `sp.logit` + `sp.margins` | `logit Y Z` + `margins, dydx(Z)` |
#
# Data are NumPy draws shared with Stata (see Chapter 2).
#
# **Differences from the book.**
# * 11.1: R's `prop.test` applies Yates' continuity correction by default;
#   Stata's `prtest` has none, so the compared test is the uncorrected score
#   test (its power is a little higher than the book's). The book's corrected
#   test, `sp.prtest(..., correct=True)`, is shown beside it but has no Stata
#   reference.
# * 11.3: the book redesigns over N = 100, 125, …, 1000 and three
#   assignment probabilities (111 designs); this port diagnoses N = 100, 500,
#   1000 × probabilities 0.1, 0.3, 0.5 (9 designs, 200 simulations each).
# * 11.4: the book reports one estimate per point of `x_range` and
#   polynomial degree; here each degree is summarised by the RMSE of its
#   predictions over the 50 points (100 simulations).
# * 11.5: with N = 10, logit and probit are often perfectly separated (one
#   arm all 0 or all 1). R's `glm` then returns divergent coefficients,
#   Stata drops the regressor, and StatsPAI drops it as well; the logit and
#   probit diagnoses therefore use only the simulations without separation.
#
# Original code for this chapter: [`declaration_11.1.R`](original/book/scripts_declarations/declaration_11.1.R) to
# [`declaration_11.5.R`](original/book/scripts_declarations/declaration_11.5.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

import rdss_sim as rs
from rdfit import diagnose, from_regress, scalars

warnings.simplefilter("ignore")
S = 500


def hc2(formula, term="Z"):
    return lambda d: from_regress(sp.regress(formula, data=d, vce="hc2"), term)


# %% [markdown]
# ## Declaration 11.1 — is the share 0.5? Power of a test of a proportion (N = 100, true share 0.55)

# %%
sims11_1 = rs.simulate("d11_1", rs.draw_11_1, S)
t = sp.prtest(sims11_1[sims11_1.sim == 1], "Y", p=0.5)
print(t)
ex11_1 = {"statistic": float(t.statistic), "pvalue": float(t.pvalue)}
ex11_1_power = float(np.mean([sp.prtest(d, "Y", p=0.5).pvalue <= 0.05 for _, d in sims11_1.groupby("sim")]))
# The book's test (prop.test, continuity corrected); not compared
power_corrected = float(np.mean([sp.prtest(d, "Y", p=0.5, correct=True).pvalue <= 0.05
                                 for _, d in sims11_1.groupby("sim")]))
print(f"power: uncorrected {ex11_1_power:.3f}, corrected (book) {power_corrected:.3f}")
ex11_1_power

# %% [markdown]
# ## Declaration 11.2 — two-arm trial, N = 100, effect from U(0, 0.5)

# %%
sims11_2 = rs.simulate("d11_2", rs.draw_10_1, S, N=100, runif_tau=True)
ex11_2_diag = diagnose(sims11_2, hc2("Y ~ Z"))
ex11_2_diag

# %% [markdown]
# ## Declaration 11.3 — power over sample sizes and assignment probabilities

# %%
power = {}
k = 0
for N in [100, 500, 1000]:
    for p in [0.1, 0.3, 0.5]:
        k += 1
        sk = rs.simulate(f"d11_3_{k}", rs.draw_10_1, 200, N=N, prob=p)
        power[f"p{k}"] = diagnose(sk, hc2("Y ~ Z")).params["power"]
ex11_3_power = scalars(**power)
ex11_3_power

# %% [markdown]
# ## Declaration 11.4 — polynomial approximations of a dip function

# %%
sims11_4 = rs.simulate("d11_4", rs.draw_11_4, 100)
for j in range(2, 7):
    sims11_4[f"X{j}"] = sims11_4.X ** j


def poly_rmse(d, k):
    cols = ["X"] + [f"X{j}" for j in range(2, k + 1)]
    fit = sp.regress("Y ~ " + " + ".join(cols), data=d[d.grid == 0])
    g = d[d.grid == 1]
    pred = fit.params["Intercept"] + g[cols].to_numpy() @ fit.params[cols].to_numpy()
    return float(np.sqrt(np.mean((pred - g.inq.to_numpy()) ** 2)))


d1 = sims11_4[sims11_4.sim == 1]
ex11_4 = scalars(**{f"A{k}": poly_rmse(d1, k) for k in range(1, 7)})
ex11_4_diag = scalars(**{f"A{k}": np.mean([poly_rmse(d, k) for _, d in sims11_4.groupby("sim")])
                         for k in range(1, 7)})
ex11_4_diag

# %% [markdown]
# ## Declaration 11.5 — OLS, logit and probit average marginal effects (N = 10)

# %%
sims11_5 = rs.simulate("d11_5", rs.draw_11_5, S)
m = sims11_5.groupby(["sim", "Z"])["Y"].mean().unstack()
ok = m[(m > 0).all(axis=1) & (m < 1).all(axis=1)].index
sims11_5_ok = sims11_5[sims11_5.sim.isin(ok)]
first = int(ok[0])
d = sims11_5[sims11_5.sim == first]
ex11_5_ols = sp.regress("Y ~ Z", data=d, vce="hc2")


def ame(model, d):
    fit = getattr(sp, model)("Y ~ Z", data=d)
    r = sp.margins(fit, data=d, variables=["Z"]).iloc[0]
    return r


def from_ame(model):
    def f(d):
        r = ame(model, d)
        return float(r["dy/dx"]), float(r["se"]), float(r["pvalue"]), float(r["ci_lower"]), float(r["ci_upper"])
    return f


r = ame("logit", d)
print(r)

# %%
ex11_5_logit = scalars(ame=r["dy/dx"], se=r["se"])
r = ame("probit", d)
ex11_5_probit = scalars(ame=r["dy/dx"], se=r["se"])
ex11_5_ols_diag = diagnose(sims11_5, hc2("Y ~ Z"))
ex11_5_logit_diag = diagnose(sims11_5_ok, from_ame("logit"))
ex11_5_probit_diag = diagnose(sims11_5_ok, from_ame("probit"))
ex11_5_logit_diag
