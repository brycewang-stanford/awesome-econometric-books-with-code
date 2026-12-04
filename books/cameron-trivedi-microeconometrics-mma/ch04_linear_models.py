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
# # Chapter 4 — Linear Models
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Chapter 4, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The authors' programs are `mma04p1wls.do`, `mma04p2qreg.do`,
# `mma04p3iv.do` and `mma04p4ivweak.do`; the Stata reference run is
# [`stata/ch04.do`](stata/ch04.do).
#
# The generated data of Sections 4.5 and 4.8 are read from the ASCII files
# the authors wrote with `outfile` (`mma04p1wls.asc`, `mma04p3iv.asc`), so
# both programs fit the book's own draws.
#
# Original code for this chapter: [`mma04p1wls.do`](original/mma04p1wls.do),
# [`mma04p2qreg.do`](original/mma04p2qreg.do),
# [`mma04p3iv.do`](original/mma04p3iv.do) and
# [`mma04p4ivweak.do`](original/mma04p4ivweak.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read, read_dct
from mma_sim import boot_counts, resample
from mmafit import Fit

# %% [markdown]
# ## 4.5.3 Table 4.3 — OLS, WLS and GLS with robust standard errors
#
# The model is $y = 1 + |x| + u$ with $u = |x| e$, so $V[u|x] = 4x^2$.
# Stata's `[aweight=w]` multiplies $y$ and $x$ by $\sqrt{w}$; in StatsPAI
# that is `weights=` (analytic weights, as in `regress`).

# %%
wls = read("mma04p1wls.asc", names=["y", "x", "e", "u"])
print(wls.describe().T)

# Stata: regress y x  /  regress y x, robust
ex4_3_ols = sp.regress("y ~ x", data=wls)
ex4_3_ols_robust = sp.regress("y ~ x", data=wls, robust="hc1")
# Stata: regress y x [aweight=1/absx]  (WLS assuming V[u] proportional to |x|)
wls["w_wls"] = 1 / wls["x"].abs()
ex4_3_wls = sp.regress("y ~ x", data=wls, weights="w_wls")
ex4_3_wls_robust = sp.regress("y ~ x", data=wls, weights="w_wls", robust="hc1")
# Stata: regress y x [aweight=1/xsq]  (GLS: V[u] proportional to x^2)
wls["w_gls"] = 1 / wls["x"] ** 2
ex4_3_gls = sp.regress("y ~ x", data=wls, weights="w_gls")
ex4_3_gls_robust = sp.regress("y ~ x", data=wls, weights="w_gls", robust="hc1")
# Stata: regress try trx trint, noconstant  (GLS by OLS on y/x, 1/x)
wls["try_"] = wls.y / wls.x
wls["trint"] = 1 / wls.x
wls["trx"] = wls.x / wls.x
ex4_3_gls_transformed = sp.regress("try_ ~ trx + trint - 1", data=wls)

table43 = pd.DataFrame({
    name: [m.params["Intercept"], m.std_errors["Intercept"], m.params["x"], m.std_errors["x"]]
    for name, m in [("OLS", ex4_3_ols), ("OLS robust", ex4_3_ols_robust), ("WLS", ex4_3_wls),
                    ("WLS robust", ex4_3_wls_robust), ("GLS", ex4_3_gls), ("GLS robust", ex4_3_gls_robust)]
}, index=["_cons", "se", "x", "se"])
print(table43.round(3))

# %% [markdown]
# ## 4.6.4 Quantile regression — Vietnam household medical expenditure
#
# `qreg` reports Stata's default standard errors (an i.i.d. sandwich with the
# Hall–Sheather bandwidth); `sp.qreg` uses the same default.

# %%
vn = read("qreg0902.dta")
vn = vn[vn.lhhex12m.notna()].reset_index(drop=True)
vn["lntotal"] = vn.lhhexp1
vn["lnmed"] = vn.lhhex12m

sec4_6_ols = sp.regress("lnmed ~ lntotal", data=vn)
sec4_6_ols_robust = sp.regress("lnmed ~ lntotal", data=vn, robust="hc1")
# Stata: qreg lnmed lntotal, quantile(.10) / (.5) / (.90)
sec4_6_q10 = sp.qreg(vn, formula="lnmed ~ lntotal", quantile=0.10)
sec4_6_q50 = sp.qreg(vn, formula="lnmed ~ lntotal", quantile=0.50)
sec4_6_q90 = sp.qreg(vn, formula="lnmed ~ lntotal", quantile=0.90)
for q, m in [(10, sec4_6_q10), (50, sec4_6_q50), (90, sec4_6_q90)]:
    print(f"q = .{q}: slope {m.params['lntotal']:.4f} ({m.std_errors['lntotal']:.4f})")

# %% [markdown]
# ### Figure 4.1 — slope as the quantile varies, bootstrap standard errors
#
# The book runs `sqreg ..., reps(200)`. The 200 resamples are drawn once in
# `mma_sim.py` and used by both programs: every quantile is refitted on each
# resample and the standard error is the standard deviation over the
# replications (what `sqreg` reports). The test of equal slopes at the 25th
# and 75th percentiles uses the bootstrap covariance, as `test
# [q25]lntotal = [q75]lntotal` does.

# %%
quantiles = list(range(5, 100, 5))
W = boot_counts("ch04_sqreg", len(vn), 200, 10101)
boot = np.empty((W.shape[1], len(quantiles)))
for r, col in enumerate(W.columns):
    sample = resample(vn, W[col])
    for j, q in enumerate(quantiles):
        boot[r, j] = sp.qreg(sample, formula="lnmed ~ lntotal", quantile=q / 100).params["lntotal"]

slopes = pd.Series({f"q{q}": sp.qreg(vn, formula="lnmed ~ lntotal", quantile=q / 100).params["lntotal"]
                    for q in quantiles})
sec4_6_fig41_slopes = Fit(slopes, pd.Series(boot.std(axis=0, ddof=1), index=slopes.index))
d = boot[:, quantiles.index(25)] - boot[:, quantiles.index(75)]
sec4_6_fig41_test_q25_q75 = ((slopes["q25"] - slopes["q75"]) / d.std(ddof=1)) ** 2
fig = pd.DataFrame({"slope": slopes.values, "lower": slopes.values - 1.96 * sec4_6_fig41_slopes.std_errors.values,
                    "upper": slopes.values + 1.96 * sec4_6_fig41_slopes.std_errors.values}, index=quantiles)
print(fig.round(4))
print("Wald test q25 = q75:", round(sec4_6_fig41_test_q25_q75, 4))
ax = fig.plot(title="Slope estimates as quantile varies")
ax.axhline(sec4_6_ols.params["lntotal"], ls="--", color="gray")

# %% [markdown]
# ## 4.8.8 Table 4.4 — instrumental variables on generated data
#
# $y = 0.5x + u$, $x = z + v$, with $u$ and $v$ correlated, $z \sim N(2, 1)$.

# %%
ivd = read("mma04p3iv.asc", names=["y", "x", "z", "u", "v"])
ivd["zcube"] = ivd.z ** 3

ex4_4_ols = sp.regress("y ~ x", data=ivd, robust="hc1")
# Stata: ivregress 2sls y (x = z), small  /  ..., robust small
ex4_4_iv_default = sp.ivreg("y ~ (x ~ z)", data=ivd)
ex4_4_iv = sp.ivreg("y ~ (x ~ z)", data=ivd, robust="hc1")
# IV as the ratio of the two reduced-form slopes
ex4_4_iv_ratio = (sp.regress("y ~ z", data=ivd).params["z"]
                  / sp.regress("x ~ z", data=ivd).params["z"])
# 2SLS by hand: the second-stage standard errors are wrong
ivd["xhat"] = sp.regress("x ~ z", data=ivd).fitted_values()
ex4_4_twosls_by_hand = sp.regress("y ~ xhat", data=ivd, robust="hc1")
# Stata: ivregress 2sls y (x = zcube), robust small
ex4_4_iv_zcube = sp.ivreg("y ~ (x ~ zcube)", data=ivd, robust="hc1")
print(pd.DataFrame({k: [m.params.iloc[-1], m.std_errors.iloc[-1]] for k, m in [
    ("OLS", ex4_4_ols), ("IV", ex4_4_iv), ("2SLS by hand", ex4_4_twosls_by_hand),
    ("IV zcube", ex4_4_iv_zcube)]}, index=["slope", "se"]).round(3))

# %% [markdown]
# ## 4.9.6 Weak instruments — Card's (1995) returns to schooling
#
# NLS Young Men, 1976 (`DATA66.dct`/`DATA66.dat`). Schooling, experience and
# experience squared are instrumented by college proximity, age and age
# squared. Note that age76 = exp76 + grade76 + 6; the book's `ivreg` keeps
# the three instruments (Stata's newer `ivregress` drops age76 and declares
# the model unidentified), so the do-file runs `version 8: ivreg`.

# %%
card = read_dct("DATA66.dct", "DATA66.dat")
card = card[card.wage76.notna() & card.grade76.notna() & (card.nlsflt == 1)].reset_index(drop=True)
exog = (["black", "south76", "smsa76"] + [f"reg{j}" for j in range(2, 10)]
        + ["smsa66", "momdad14", "sinmom14", "nodaded", "nomomed", "daded", "momed"]
        + [f"famed{j}" for j in range(1, 9)])
X = " + ".join(exog)
endog = "grade76 + exp76 + expsq76"
inst = "col4 + age76 + agesq76"

sec4_9_ols = sp.regress(f"wage76 ~ {endog} + {X}", data=card)
# Stata's `estat hettest` default: fitted values, normal-errors version
sec4_9_hettest = sp.estat(sec4_9_ols, "hettest", print_results=False, variables="fitted",
                          version="normal")["statistic"]
sec4_9_ols_robust = sp.regress(f"wage76 ~ {endog} + {X}", data=card, robust="hc1")
iv = sp.ivreg(f"wage76 ~ ({endog} ~ {inst}) + {X}", data=card)
iv_robust = sp.ivreg(f"wage76 ~ ({endog} ~ {inst}) + {X}", data=card, robust="hc1")
print(iv.summary())
# Stata's ivreg lists the instrumented regressors first
order = ["grade76", "exp76", "expsq76"] + exog + ["Intercept"]
sec4_9_iv = Fit(iv.params[order], iv.std_errors[order], int(iv.nobs))
sec4_9_iv_robust = Fit(iv_robust.params[order], iv_robust.std_errors[order], int(iv_robust.nobs))

# %%
# First stages: R-squared and the F test of the three excluded instruments
fs = {}
for v in ["grade76", "exp76", "expsq76"]:
    fs[v] = sp.regress(f"{v} ~ {inst} + {X}", data=card)
sec4_9_r2_grade = fs["grade76"].r2
sec4_9_F_grade = sp.test(fs["grade76"], ["col4 = 0", "age76 = 0", "agesq76 = 0"])
sec4_9_r2_grade_noexcl = sp.regress(f"grade76 ~ {X}", data=card).r2
sec4_9_r2_exp = fs["exp76"].r2
sec4_9_F_exp = sp.test(fs["exp76"], ["col4 = 0", "age76 = 0", "agesq76 = 0"])
sec4_9_r2_expsq = fs["expsq76"].r2
sec4_9_F_expsq = sp.test(fs["expsq76"], ["col4 = 0", "age76 = 0", "agesq76 = 0"])

# Shea's partial R-squared for schooling
x1res = sp.regress(f"grade76 ~ exp76 + expsq76 + {X}", data=card).residuals()
hat = card.copy()
for v in ["grade76", "exp76", "expsq76"]:
    hat[f"{v}hat"] = fs[v].fitted_values()
x1hatres = sp.regress(f"grade76hat ~ exp76hat + expsq76hat + {X}", data=hat).residuals()
sec4_9_shea = np.corrcoef(x1res, x1hatres)[0, 1] ** 2
print({"R2 grade": sec4_9_r2_grade, "F grade": sec4_9_F_grade["statistic"],
       "R2 grade without excluded": sec4_9_r2_grade_noexcl, "Shea partial R2": sec4_9_shea})
