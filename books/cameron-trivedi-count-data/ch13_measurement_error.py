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
# # Chapter 13 — Measurement errors: a simulation (Table 13.1)
#
# Cameron and Trivedi, *Regression Analysis of Count Data* (2nd ed.),
# Chapter 13, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch13.do`](stata/ch13.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Data: two
# simulated samples of 10,000 from the Poisson regression
# `y ~ Poisson(exp(x1* + x2))`, where the true regressor `x1*` is observed
# twice with error, `x1 = x1* + e1` and `z = x1* + e2`. In Panel A the
# variables are normal with standard deviation 0.4; in Panel B they are
# centred chi-square(1) draws with the same variance.
#
# | Stata | StatsPAI |
# |---|---|
# | `summarize y, detail` | `sp.sumstats(..., percentile_method="stata")` |
# | `regress ylinear x1 x2` | `sp.regress("ylinear ~ x1 + x2", data=d)` |
# | `poisson y x1 x2` | `sp.poisson("y ~ x1 + x2", data=d)` |
# | `gmm (y - exp({xb:x1 x2} + {b0})), instruments(z x2) onestep` | `sp.ivpoisson(d, "y", x="x2", endog="x1", instruments="z", method="onestep")` |
# | `simex (y = x2) (w1: x1 z), family(poisson)` (not run) | `sp.simex("y ~ w1 + x2", data, error_sd={"w1": s}, family="poisson")` |
#
# How the numbers compare: the samples are drawn here with NumPy and
# written to the data cache for the Stata run, so both programs use the same
# data; the book's numbers come from Stata's generator and differ by
# sampling error.
#
# Not covered: regression calibration (`rcal`), the instrumental-variables
# approximation of `qvf` and the structural maximum likelihood of `cme`
# (commented out by the authors): StatsPAI has none of them. SIMEX, also
# commented out, is run below with `sp.simex` for illustration but not
# compared: the Stata Journal `simex` command is not installed for the
# reference run. The negative binomial runs that the authors mark "not in
# book" are left out too.
#
# Original code for this chapter: [`racd13.do`](original/racd13.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from racdfit import relabel, simfile, summ

rng = np.random.default_rng(10101)
N = 10_000


def draw(kind):
    if kind == "normal":
        g = lambda: rng.normal(0, 0.4, size=N)  # noqa: E731
    else:
        g = lambda: 0.4 * (rng.chisquare(1, size=N) - 1) / np.sqrt(2)  # noqa: E731
    x1star, e1, e2, x2 = g(), g(), g(), g()
    mu = x1star + x2
    return pd.DataFrame({"x1star": x1star, "x2": x2, "x1": x1star + e1, "z": x1star + e2,
                         "y": rng.poisson(np.exp(mu)), "ylinear": mu + rng.normal(size=N)})


dn, dc = draw("normal"), draw("chi2")
dn.to_csv(simfile("sim_ch13_normal"), index=False)
dc.to_csv(simfile("sim_ch13_chi2"), index=False)


def nl2sls(d):
    m = sp.ivpoisson(d, y="y", x=["x2"], endog=["x1"], instruments=["z"], method="onestep", vce="robust",
                     tol=1e-12)
    cons = next(c for c in m.params.index if c in ("_cons", "const", "Intercept"))
    return relabel(m, ["xb_x1", "xb_x2", "b0__cons"], ["x1", "x2", cons])


def table(true, naive, nl):
    """Table 13.1 layout: the coefficient of the true or mismeasured x1, of x2, and the constant."""
    return pd.DataFrame({"true": true.params[["x1star", "x2", "Intercept"]].to_numpy(),
                         "naive": naive.params[["x1", "x2", "Intercept"]].to_numpy(),
                         "NL2SLS": nl.params.to_numpy()}, index=["x1 (x1*)", "x2", "_cons"]).round(3)


# %% [markdown]
# ## Panel A: normal regressors and errors
#
# ```stata
# summarize y, detail
# regress ylinear x1star x2      // linear model, true regressor
# regress ylinear x1 x2          // mismeasured regressor
# poisson y x1star x2            // true
# poisson y x1 x2                // naive
# gmm (y - exp({xb:x1 x2} + {b0})), instruments(z x2) onestep   // NL2SLS
# ```
# The second measurement `z` is a valid instrument for `x1`: its error is
# independent of `e1`.

# %%
sec13_5_n_summ = summ(dn, ["y", "x1star", "x1", "z", "x2"])
sec13_5_n_ols_true = sp.regress("ylinear ~ x1star + x2", data=dn)
sec13_5_n_ols_naive = sp.regress("ylinear ~ x1 + x2", data=dn)
sec13_5_n_true = sp.poisson("y ~ x1star + x2", data=dn)
sec13_5_n_naive = sp.poisson("y ~ x1 + x2", data=dn)
sec13_5_n_nl2sls = nl2sls(dn)
print(table(sec13_5_n_true, sec13_5_n_naive, sec13_5_n_nl2sls))

# %% [markdown]
# ## Panel B: chi-square regressors and errors
#
# ```stata
# generate x1star = 0.4*(rchi2(1)-1)/sqrt(2)    // and e1, e2, x2
# ```
# The same commands on the skewed design.

# %%
sec13_5_c_summ = summ(dc, ["y", "x1star", "x1", "z", "x2"])
sec13_5_c_ols_true = sp.regress("ylinear ~ x1star + x2", data=dc)
sec13_5_c_ols_naive = sp.regress("ylinear ~ x1 + x2", data=dc)
sec13_5_c_true = sp.poisson("y ~ x1star + x2", data=dc)
sec13_5_c_naive = sp.poisson("y ~ x1 + x2", data=dc)
sec13_5_c_nl2sls = nl2sls(dc)
print(table(sec13_5_c_true, sec13_5_c_naive, sec13_5_c_nl2sls))

# %% [markdown]
# ## SIMEX (illustration, not compared)
#
# ```stata
# matrix theta=(0,.5,1,1.5,2,2.5,3,3.5)
# simex (y = x2) (w1: x1 z), family(poisson) theta(theta) median bstrap brep(400) seed(10101)
# ```
# The two measurements are averaged, `w1 = (x1 + z)/2`, whose error
# variance is `Var(x1 − z)/4`. `sp.simex` adds extra noise at each λ of the
# authors' grid, refits the Poisson and extrapolates back to λ = −1
# (quadratic extrapolant, asymptotic variance; Stata's run bootstraps).

# %%
for tag, d in (("normal", dn), ("chi-square", dc)):
    d = d.assign(w1=(d.x1 + d.z) / 2)
    sd_u = float(np.sqrt(np.var(d.x1 - d.z, ddof=1) / 4))
    sx = sp.simex("y ~ w1 + x2", data=d, error_sd={"w1": sd_u}, family="poisson",
                  lambdas=(0.5, 1, 1.5, 2, 2.5, 3, 3.5), B=100, variance="asymptotic", seed=10101)
    print(tag, pd.DataFrame({"b": sx.params, "se": sx.std_errors}).round(3).to_dict("index"))
