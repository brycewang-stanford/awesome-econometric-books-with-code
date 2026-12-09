# %% [markdown]
# # Chapter 19 — Complex designs (structural estimation, meta-analysis and coordinated trials)
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 19. Stata reference: [`stata/ch19.do`](stata/ch19.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `metafor::rma(yi, sei, method = "REML")` | `sp.meta_analysis(est, se, method="REML")` | `meta set est se` + `meta summarize, random(reml)` |
# | `metafor::rma(yi, sei, method = "FE")` | `sp.meta_analysis(est, se, method="fixed")` | `meta summarize, common` |
# | `lm_robust(Y ~ Z_implemented)` per site (HC2) | `sp.regress(..., vce="hc2")` | `regress ..., vce(hc2)` |
# | `bbmle::mle2(minuslogl, start, method = "L-BFGS-B")` | `sp.mle(loglik, start, data)` | `mlexp (...)` |
#
# Data are NumPy draws shared with Stata (see Chapter 2). Each diagnosis
# reports, for the summary effect μ, bias, RMSE, power, coverage, mean
# standard error and mean estimate (normal-based tests and intervals, as
# metafor's by default), plus the mean estimate of τ².
#
# **Not covered:**
# * Declaration 19.1 (heterogeneous effects found with a causal forest,
#   `grf::causal_forest`, then OLS in the subgroups it predicts): the forest is
#   random and differs between implementations, so the subgroups, and every
#   estimate after them, cannot be matched.
#
# Original code for this chapter: [`declaration_19.2.R`](original/book/scripts_declarations/declaration_19.2.R),
# [`declaration_19.3.R`](original/book/scripts_declarations/declaration_19.3.R),
# [`declaration_19.4.R`](original/book/scripts_declarations/declaration_19.4.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from scipy.special import loggamma
from scipy.stats import norm

import rdss_sim as rs
from rdfit import Fit, diagnose, scalars

warnings.simplefilter("ignore")
S = 500
Z975 = norm.ppf(0.975)


def meta(est, se, method):
    r = sp.meta_analysis(np.asarray(est), np.asarray(se), method=method)
    # metafor's fixed-effects fit has no tau^2 (reported as 0); with method="fixed"
    # StatsPAI still reports a heterogeneity estimate in .tau2, which is not the model's
    return float(r.estimate), float(r.se), float(r.tau2) if method != "fixed" else 0.0


def meta_diag(rows, target):
    """rows: (mu, se, tau2) per simulation; target: the inquiry for mu."""
    r = pd.DataFrame(rows, columns=["mu", "se", "tau2"])
    err = r.mu - target
    p = 2 * norm.sf(np.abs(r.mu / r.se))
    cover = (r.mu - Z975 * r.se <= target) & (target <= r.mu + Z975 * r.se)
    return scalars(bias=err.mean(), rmse=np.sqrt((err ** 2).mean()), power=(p <= 0.05).mean(),
                   coverage=cover.mean(), mean_se=r.se.mean(), mean_est=r.mu.mean(), mean_tau2=r.tau2.mean())


# %% [markdown]
# ## Declaration 19.2 — a structural model of bargaining, fitted by maximum likelihood
#
# 200 proposers in a two-round bargaining game; a share α follow a norm and
# offer 0.75, the others the equilibrium offer, δ when they move first
# (Z = 1) and 1 − δ otherwise. Offers are Beta with that mean and precision
# κ. The three parameters (κ = 2, δ = 0.8, α = 0.5) are estimated by
# maximum likelihood on the mixture density. The book uses `mle2` with box
# constraints (L-BFGS-B); `sp.mle` and Stata's `mlexp` maximise without
# them, which gives the same maximum when it is inside the box, as in every
# simulation here. Standard errors are from the observed information, tests
# and intervals normal-based. 100 simulations.

# %%
def lbeta_pdf(y, a, b):
    # loggamma takes complex arguments, so sp.mle can use complex-step derivatives
    return loggamma(a + b) - loggamma(a) - loggamma(b) + (a - 1) * np.log(y) + (b - 1) * np.log1p(-y)


def loglik19_2(theta, d):
    k, delta, a = theta
    z, y = d["Z"].to_numpy(), d["Y"].to_numpy()
    m = z * delta + (1 - z) * (1 - delta)
    return np.log(a * np.exp(lbeta_pdf(y, k * 0.75, k * 0.25))
                  + (1 - a) * np.exp(lbeta_pdf(y, k * m, k * (1 - m))))


START = {"k": 2.0, "d": 0.5, "a": 0.5}
sims19_2 = rs.simulate("d19_2", rs.draw_19_2, 100)
fits19_2 = {s: sp.mle(loglik19_2, START, d) for s, d in sims19_2.groupby("sim")}
ex19_2 = fits19_2[1]
print(ex19_2.summary())


def mle_term(name):
    def f(d):
        r = fits19_2[d["sim"].iloc[0]]
        b, se = float(r.params[name]), float(r.std_errors[name])
        return b, se, 2 * norm.sf(abs(b / se)), b - Z975 * se, b + Z975 * se
    return f


for name in ["k", "d", "a"]:
    globals()[f"ex19_2_{name}_diag"] = diagnose(sims19_2, mle_term(name), inq=f"inq_{name}")
ex19_2_d_diag

# %% [markdown]
# ## Declaration 19.3 — random- and fixed-effects meta-analysis of 200 studies (τ = 0 and τ = 1)

# %%
for t in [0, 1]:
    sk = rs.simulate(f"d19_3_tau{t}", rs.draw_19_3, S, tau=float(t))
    for m, tag in [("REML", "reml"), ("fixed", "fe")]:
        rows = [meta(d.estimate, d.std_error, m) for _, d in sk.groupby("sim")]
        globals()[f"ex19_3_tau{t}_{tag}"] = meta_diag(rows, 0.2)
d = sk[sk.sim == 1]
r = sp.meta_analysis(d.estimate.to_numpy(), d.std_error.to_numpy(), method="REML")
print(r.summary())
ex19_3 = Fit(pd.Series({"mu": r.estimate, "tau2": r.tau2}), pd.Series({"mu": r.se, "tau2": 0.0}))
ex19_3_tau1_reml

# %% [markdown]
# ## Declaration 19.4 — five coordinated trials, then a random-effects meta-analysis
#
# Each site's effect is estimated with OLS (HC2); the five estimates are
# pooled by REML. Two inquiries: the average implemented effect and the
# average effect of the common treatment.

# %%
def site_estimates(d):
    out = []
    for _, g in d.groupby("site"):
        f = sp.regress("Y ~ Z", data=g, vce="hc2")
        out.append((f.params["Z"], f.std_errors["Z"]))
    return np.array(out)


for c in ["high", "low"]:
    sk = rs.simulate(f"d19_4_{c}", rs.draw_19_4, S, coordination=c)
    rows, impl, common = [], [], []
    for _, d in sk.groupby("sim"):
        e = site_estimates(d)
        rows.append(meta(e[:, 0], e[:, 1], "REML"))
        impl.append(d.inq_impl.iloc[0]); common.append(d.inq_common.iloc[0])
    r = pd.DataFrame(rows, columns=["mu", "se", "tau2"])
    for inq, tag in [(np.array(impl), "impl"), (np.array(common), "common")]:
        err = r.mu - inq
        cover = (r.mu - Z975 * r.se <= inq) & (inq <= r.mu + Z975 * r.se)
        globals()[f"ex19_4_{c}_{tag}"] = scalars(bias=err.mean(), rmse=np.sqrt((err ** 2).mean()),
                                                 coverage=cover.mean(), mean_est=r.mu.mean(), mean_se=r.se.mean())
ex19_4_low_common
