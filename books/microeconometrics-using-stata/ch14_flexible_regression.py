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
# # Chapter 14 — Flexible Regression: Finite Mixtures and Splines
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 14,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch14.do`](stata/ch14.do) runs the authors'
# `mus214flexreg.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `mkspline` is `sp.mkspline` and `lowess` is `sp.lowess`. Left out: the
# simulated densities of 14.2, `npregress` (no series or cross-validated
# kernel estimator with Stata's bandwidth rule), `fp` with fixed powers
# (`sp.fracpoly` searches the powers; it cannot fix them at 1 2 3 4),
# `orthpoly`, `gam`, and `contrast` after `fmm` (the same test as the
# `test` that is compared).
#
# Original code for this chapter:
# [`mus214flexreg.do`](original/mus214flexreg.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data, sim_csv
from musfit import Fit, mg, summ

mab = read_data("mus214mabelfmm")
xl = ["logyhrs", "female", "childu5", "expr", "exprsq", "pgradoth", "pracsize"]
f = "logyearn ~ " + " + ".join(xl)
sec14_2_summ = summ(mab, ["logyearn"] + xl)
sec14_2_ols = sp.regress(f, data=mab, robust="hc1")
mab["uhat"] = np.asarray(sec14_2_ols.residuals())
sec14_2_uhat = summ(mab, ["uhat"])

# %% [markdown]
# ## 14.2 — A two-component finite mixture of regressions
#
# ```stata
# fmm 2, vce(robust): regress logyearn $xlist
# estat lcmean
# estat lcprob
# predict postprob*, classposteriorpr
# ```

# %%
m2 = sp.fmm(f, data=mab, k=2, vce="robust", seed=10101)
print(m2.summary())


def mixture_fit(m, cons_first):
    """Coefficients in the order of Stata's e(b): the class-membership terms,
    then each regressor for class 1 and class 2, the constants and variances."""
    names = list(cons_first)
    for v in [t for t in ["logyhrs", "female", "childu5", "expr", "exprsq", "pgradoth", "pracsize"]
              if f"logyearn:1.Class#{t}" in m.params.index] + ["_cons"]:
        names += [f"logyearn:1.Class#{v}", f"logyearn:2.Class#{v}"]
    names += ["/var(e.logyearn)#1.Class", "/var(e.logyearn)#2.Class"]
    labels = [n.replace("_cons", "constant") for n in names]
    return names, labels


names, labels = mixture_fit(m2, ["2.Class:_cons"])
sec14_2_fmm2 = Fit(pd.Series(m2.params[names].to_numpy(), index=labels),
                   pd.Series(m2.std_errors[names].to_numpy(), index=labels), nobs=m2.n_obs)
sec14_2_ll2 = m2.loglik
sec14_2_lcmean1, sec14_2_lcmean2 = (float(v) for v in m2.class_means["estimate"])
sec14_2_lcprob1 = float(m2.class_probs["estimate"].iloc[0])
sec14_2_lcprob1_se = float(m2.class_probs["std_error"].iloc[0])
post = np.asarray(m2.posterior)
r = summ(pd.DataFrame({"postprob1": post[:, 0]}), ["postprob1"])
sec14_2_post = r
print(m2.class_probs)

# %% [markdown]
# Marginal effect of `female` on the mixture mean, and tests that the two
# classes share slopes.

# %%
# E[y] = p1*x'b1 + (1-p1)*x'b2, so dE[y]/dfemale = p1*b1 + (1-p1)*b2
b, V = m2.params, m2.vcov
idx = list(b.index)
theta = b.to_numpy()
cov = np.asarray(V)


def ame_female(t):
    q1 = 1 / (1 + np.exp(t[idx.index("2.Class:_cons")]))
    return q1 * t[idx.index("logyearn:1.Class#female")] + (1 - q1) * t[idx.index("logyearn:2.Class#female")]


grad = np.array([(ame_female(theta + 1e-6 * e) - ame_female(theta - 1e-6 * e)) / 2e-6
                 for e in np.eye(len(theta))])
sec14_2_margins_female = mg(pd.DataFrame({"margin": [ame_female(theta)], "se": [np.sqrt(grad @ cov @ grad)]}))


def wald(rows):
    R = np.zeros((len(rows), len(theta)))
    for i, (a, c) in enumerate(rows):
        R[i, idx.index(a)], R[i, idx.index(c)] = 1, -1
    d = R @ theta
    return float(d @ np.linalg.solve(R @ cov @ R.T, d))


sec14_2_test1 = wald([("logyearn:1.Class#logyhrs", "logyearn:2.Class#logyhrs")])
sec14_2_test2 = wald([("logyearn:1.Class#female", "logyearn:2.Class#female"),
                      ("logyearn:1.Class#childu5", "logyearn:2.Class#childu5")])

# %%
m1 = sp.fmm(f, data=mab, k=1)
sec14_2_fmm1_ll, sec14_2_fmm1_aic, sec14_2_fmm1_bic = m1.loglik, m1.aic, m1.bic
m3 = sp.fmm(f, data=mab, k=3, vce="robust", seed=10101)
sec14_2_fmm3_ll, sec14_2_fmm3_bic = m3.loglik, m3.bic
print(pd.DataFrame({"loglik": [m1.loglik, m2.loglik, m3.loglik], "BIC": [m1.bic, m2.bic, m3.bic]},
                   index=[1, 2, 3]))

# %% [markdown]
# ### Female in the class-membership probability
#
# Stata's `lcbase(2)` models the probability of class 1 relative to class 2;
# StatsPAI's base is class 1, so the membership coefficients change sign
# (their standard errors do not).
#
# The book's command stops at a local maximum of the likelihood
# (−4,014.12). `sp.fmm`, which tries 10 starts, reaches −3,973.46; Stata
# reaches the same with random starting values, and that fit is the one
# compared.

# %%
mc = sp.fmm("logyearn ~ logyhrs + expr + exprsq + pgradoth + pracsize", data=mab, k=2,
            class_covariates="female", vce="robust", seed=10101)
slopes = ["logyhrs", "expr", "exprsq", "pgradoth", "pracsize", "_cons"]
nm = [f"logyearn:{c}.Class#{v}" for v in slopes for c in (1, 2)] + ["/var(e.logyearn)#1.Class",
                                                                  "/var(e.logyearn)#2.Class"]
memb = [t for t in mc.params.index if t.startswith("2.Class:")]
memb = sorted(memb, key=lambda t: t.endswith("_cons"))
b_l = np.r_[-mc.params[memb].to_numpy(), mc.params[nm].to_numpy()]
s_l = np.r_[mc.std_errors[memb].to_numpy(), mc.std_errors[nm].to_numpy()]
lab = [f"t{j}" for j in range(len(b_l))]
sec14_2_fmm_lcprob = Fit(pd.Series(b_l, index=lab), pd.Series(s_l, index=lab), nobs=mc.n_obs)
print(mc.summary())
sec14_2_lcprob_ll = mc.loglik
sec14_2_lcprob_ll_default = mc.loglik        # the book's command, with random starts in Stata

# %% [markdown]
# ## 14.3–14.5 — Semiparametric regression with splines
#
# y = 1 + x1 + x2 + z + z² + 2e, N = 200 (`mus_data.sim_csv`).

# %%
d = pd.read_csv(sim_csv("ch14_semi", 200, {"n1": "normal", "n2": "normal", "n3": "normal", "e": "normal"}, 10111))
d["x1"] = d.n1
d["x2"] = d.n2 + 0.5 * d.x1
d["z"] = d.n3 + 0.5 * d.x1
d["zsq"] = d.z ** 2
d["y"] = 1 + d.x1 + d.x2 + d.z + d.zsq + 2 * d.e
sec14_3_summ = summ(d, ["y", "x1", "x2", "z"])
sec14_3_true = sp.regress("y ~ x1 + x2 + z + zsq", data=d)
q = sp.regress("y ~ z + I(z**2) + I(z**3) + I(z**4)", data=d, robust="hc1")
sec14_3_quartic = q

# piecewise-linear splines with knots at -1 and 1
d["zseg1"] = d.z
d["zseg2"] = np.where(d.z > -1, d.z + 1, 0)
d["zseg3"] = np.where(d.z > 1, d.z - 1, 0)
sec14_4_piecewise = sp.regress("y ~ zseg1 + zseg2 + zseg3", data=d, robust="hc1")
# mkspline zmk1 -1 zmk2 1 zmk3 = z, marginal builds the same three regressors
d = d.join(sp.mkspline(d, "z", knots=[-1, 1], marginal=True, prefix="zmk"))
sec14_4_mkspline = sp.regress("y ~ zmk1 + zmk2 + zmk3", data=d, robust="hc1")
sec14_4_partial = sp.regress("y ~ x1 + x2 + zmk1 + zmk2 + zmk3", data=d, robust="hc1")

# %% [markdown]
# ### A restricted cubic spline with five knots
#
# `mkspline zspline = z, cubic nknots(5)` places knots at the 5, 27.5, 50,
# 72.5 and 95 percentiles and builds Harrell's basis: `sp.mkspline(cubic=True)`.

# %%
rcs = sp.mkspline(d, "z", cubic=True, nknots=5, prefix="zspline")
for j, k in enumerate(rcs.attrs["knots"], start=1):
    globals()[f"sec14_4_knot{j}"] = k
d = d.join(rcs)
sec14_4_natural = sp.regress("y ~ zspline1 + zspline2 + zspline3 + zspline4", data=d, robust="hc1")
d["yhatnatural"] = np.asarray(sec14_4_natural.predict(d))
sec14_4_yhatnat = summ(d, ["yhatnatural"])

# %% [markdown]
# ## 14.5 — Local linear regression
#
# `lpoly y z, degree(1) kernel(epan2)` with Stata's rule-of-thumb bandwidth:
# `bandwidth="rot"` (`sp.lpoly`'s own default is Silverman's rule).

# %%
lp = sp.lpoly(d, y="y", x="z", degree=1, kernel="epanechnikov", bandwidth="rot", grid=d.z.to_numpy())
sec14_5_bwidth = lp.bandwidth
sec14_5_lpoly = summ(pd.DataFrame({"yhatlpoly": np.asarray(lp.fitted)}), ["yhatlpoly"])

# %% [markdown]
# `lowess y z, generate(yhatlowess)`: Stata's running-line smoother with
# bandwidth 0.8 and tricube weights.

# %%
lw = sp.lowess(d, "y", "z")
sec14_5_lowess = summ(pd.DataFrame({"yhatlowess": np.asarray(lw.fitted)}), ["yhatlowess"])

# %%
PARITY_ZERO = {"sec14_2_uhat": {"mean_uhat": "se"}}     # psum writes the standard deviation there
PARITY_NOTES = {
    "sec14_2_uhat": "the mean of OLS residuals is zero by construction (2.7e-16 and 3.6e-18): its "
                    "difference is divided by the standard deviation of the residuals",
    "sec14_2_lcprob_ll_default": "the reference is Stata with random starting values; the book's command stops at a local maximum "
        "(-4014.12)",
}
