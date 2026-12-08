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
# # Chapter 21 — Time series models of heteroskedasticity
#
# Hamilton, *Time Series Analysis* (1994), Chapter 21 (pp. 660–665): an
# AR(1) for the U.S. federal funds rate, 1955:1–2000:12, the test for ARCH
# effects in its residuals, and the ARCH(2) model of its variance estimated
# by maximum likelihood and by GMM, as RcompHam94's `p660.R` computes them,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch21.do`](stata/ch21.do).
#
# | R (RcompHam94) | StatsPAI | Stata |
# |---|---|---|
# | `dynlm(y ~ 1 + L(y))` | `sp.regress("y ~ L_y", d)` | `regress y L.y` |
# | `dynlm(u2 ~ 1 + L(u2,1:4))`, `Wald.F.Test`, T·R² | `sp.regress`, `sp.test`, `n_obs * r2` | `regress u2 L(1/4).u2`, `test`, `estat archlm, lags(4)` after `regress y L.y` |
# | `optim(fn=arch.normal)`: AR(1) mean, ARCH(2) variance [21.1.19], QML s.e. [21.1.21] | `sp.garch(y, p=0, q=2, ar=1, vce="oim"/"robust")` | `arch y, ar(1) arch(1/2)`, `vce(oim)` / `vce(robust)` |
# | `GMM.estimates()`: the moments of p. 664, W = I then Ŝ⁻¹ | `sp.gmm(moments, theta0, method="twostep")` | `gmm (...)`, `twostep winitial(identity)` |
#
# **The book's numbers and the model.** RcompHam94 writes the mean as a
# regression, y_t = β₀ + β₁ y_{t−1} + u_t, and maximises the likelihood of
# the observations after the first two with Nelder–Mead from crude starting
# values. `sp.garch` has no regressors in the mean: its `ar=1` is the AR(1)
# written as an AR disturbance, y_t = μ + u_t, u_t = ρ u_{t−1} + ε_t, with
# pre-sample disturbances at zero, which is Stata's `arch y, ar(1)`. So
# StatsPAI is compared with that Stata model; the regression form (Stata
# `arch y L.y, arch(1/2)`, the book's) is not available in StatsPAI.
#
# **Not covered.** The scaled-t ARCH likelihood `arch.scaled.t` of `p660.R`,
# which the script defines but never fits, and the plot (Figure 21.1).
#
# Original code for this chapter:
# [`p660.R`](original/RcompHam94/demo/p660.R), explained in
# [`p660.H`](original/RcompHam94/doc/p660.H)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ham_data import read
from hamfit import Fit, scalars, window, lag

PARITY_NOTES = {
    k: "StatsPAI difference: the maximum of the ARCH(2) likelihood has alpha1 + alpha2 = 1.49 (Stata, "
       "log likelihood -206.512); sp.garch keeps alpha1 + alpha2 <= 1 and stops on that boundary "
       "(alpha1 0.742, alpha2 0.258, log likelihood -207.353)"
    for k in ("ex21_660_arch2", "ex21_660_arch2_robust", "ex21_660_arch2_ll")
}
PARITY_NOTES["ex21_660_arch2_boundary"] = (
    "StatsPAI difference: on the boundary alpha1 + alpha2 = 1 sp.garch stops just short of the constrained "
    "maximum (log likelihood -207.352959 vs Stata's -207.352935 with the constraint imposed; alpha2 0.25829 "
    "vs 0.25846), so the two likelihoods are the same function. StatsPAI main ([Unreleased]) reaches the "
    "constrained maximum (-207.352935, alpha2 0.258461) and warns that it stopped on the boundary")

s = window(read("fedfunds"), 1955.0, 2000 + 11 / 12)
y = s.FFED.to_numpy()
d = pd.DataFrame({"y": y})
d["L_y"] = lag(y)
print(len(y))

# %% [markdown]
# ## AR(1) for the federal funds rate and the test for ARCH effects (p. 664)
#
# ```r
# y.lm <- dynlm(y ~ 1 + L(y), ...)
# u2.lms <- summary(dynlm(u2 ~ 1 + L(u2,1:4), zooreg(data.frame(u2=y.lm$residuals^2))))
# F34 <- Wald.F.Test(...)   # lags 3 and 4;   F234: lags 2-4;   T R^2
# ```
#
# Stata: `regress y L.y`; `estat archlm, lags(4)`; `regress u2 L(1/4).u2`; `test L3.u2 L4.u2`; `test L2.u2 L3.u2 L4.u2`

# %%
ex21_660_ar1 = sp.regress("y ~ L_y", d)
u = pd.DataFrame({"u2": np.asarray(ex21_660_ar1.residuals(), float) ** 2})
for k in range(1, 5):
    u[f"L{k}"] = lag(u.u2, k)
ex21_660_u2 = sp.regress("u2 ~ L1 + L2 + L3 + L4", u)
ex21_660_F34 = sp.test(ex21_660_u2, ["L3 = 0", "L4 = 0"])
ex21_660_F234 = sp.test(ex21_660_u2, ["L2 = 0", "L3 = 0", "L4 = 0"])
ex21_660_TR2 = ex21_660_u2.nobs * ex21_660_u2.r2
print(ex21_660_ar1.params, ex21_660_u2.params, ex21_660_F34["statistic"], ex21_660_F234["statistic"],
      ex21_660_TR2, sep="\n")

# %% [markdown]
# ## ARCH(2) by maximum likelihood, with observed-information and quasi-ML (robust) standard errors
#
# ```r
# THETA <- c(beta=y.lm$coefficients, zeta=var(y.lm$residuals), alpha=c(.1,.1))
# optimizer.results <- optim(par=THETA, fn=arch.normal, gr=NULL, YT=YT)
# se <- arch.standard.errors(optimizer.results$par, YT)   # [21.1.21] sandwich
# ```
#
# Stata: `arch y, ar(1) arch(1/2) technique(nr) ... vce(oim)`, and `vce(robust)`


# %%
def arch_fit(g):
    names = ["mu", "ar[1]", "alpha[1]", "alpha[2]", "omega"]
    out = ["_cons", "ARMA_ar1", "ARCH_arch1", "ARCH_arch2", "ARCH_cons"]
    return Fit(pd.Series(g.params[names].to_numpy(), index=out),
               pd.Series(g.std_errors[names].to_numpy(), index=out), nobs=g.n)


g_oim = sp.garch(y, p=0, q=2, ar=1, vce="oim")
g_rob = sp.garch(y, p=0, q=2, ar=1, vce="robust")
ex21_660_arch2 = arch_fit(g_oim)
ex21_660_arch2_robust = arch_fit(g_rob)
ex21_660_arch2_ll = g_oim.log_likelihood
print(g_oim.summary())

# %% [markdown]
# `sp.garch` stops on the boundary α₁ + α₂ = 1. Stata's fit with that
# constraint imposed (`constraint [ARCH]L.arch + [ARCH]L2.arch = 1`) shows
# whether the two likelihoods are the same function: the estimates and the
# log likelihood are compared here (the standard errors of a constrained
# fit are not). StatsPAI 1.47.0 stops just short of the constrained
# maximum, with standard errors of about 1e-18 and no message; StatsPAI
# main (CHANGELOG [Unreleased]) reaches it (log likelihood −207.352935),
# warns, and gives the standard errors of the constrained model (0.053556
# for both α, as Stata's `arch ..., constraints()`). Neither version
# reaches the unconstrained maximum that Stata reports.

# %%
gp = g_oim.params
ex21_660_arch2_boundary = scalars(mu=gp["mu"], ar1=gp["ar[1]"], alpha1=gp["alpha[1]"], alpha2=gp["alpha[2]"],
                                  omega=gp["omega"], ll=g_oim.log_likelihood)
print(ex21_660_arch2_boundary)

# %% [markdown]
# ## ARCH(2) by GMM (p. 664)
#
# The moments are h_t = [u_t x_t ; (u_t² − z_t′δ) z_t] with
# x_t = (1, y_{t−1}), u_t = y_t − x_t′β and z_t = (1, u²_{t−1}, u²_{t−2}),
# δ = (ζ, α₁, α₂), for t = 4, …, 552 (549 observations). Five moments for
# five parameters: the model is exactly identified, so W does not matter
# and the estimates solve the sample moments. R minimises the criterion
# with Nelder–Mead, which stops short of the solution.
#
# ```r
# h <- function(wt, THETA) { ...; c(ut * xt, (ut^2 - t(zt) %*% c(zeta, alpha)) * zt) }   # page 664
# estimates <- GMM.estimates(YT=w, h=h, THETA=THETA, S.estimator)
# ```
#
# Stata: `gmm (u) (u*L.y) (v) (v*u1^2) (v*u2^2), twostep winitial(identity)`

# %%
Y = y[3:]
Y1, Y2, Y3 = y[2:-1], y[1:-2], y[:-3]


def moments(theta, data=None):
    b0, b1, z, a1, a2 = theta
    ut = Y - b0 - b1 * Y1
    u1 = Y1 - b0 - b1 * Y2
    u2 = Y2 - b0 - b1 * Y3
    v = ut ** 2 - z - a1 * u1 ** 2 - a2 * u2 ** 2
    return np.column_stack([ut, ut * Y1, v, v * u1 ** 2, v * u2 ** 2])


b_ols = ex21_660_ar1.params
theta0 = np.array([b_ols["Intercept"], b_ols["L_y"], np.var(np.asarray(ex21_660_ar1.residuals()), ddof=1), 0.1, 0.1])
gm = sp.gmm(moments, theta0, method="twostep", small=False, param_names=["b0", "b1", "zeta", "alpha1", "alpha2"])
ex21_660_gmm = Fit(pd.Series(gm.params.to_numpy(), index=["b0", "b1", "zeta", "alpha1", "alpha2"]),
                   pd.Series(gm.std_errors.to_numpy(), index=["b0", "b1", "zeta", "alpha1", "alpha2"]), nobs=len(Y))
print(ex21_660_gmm)
