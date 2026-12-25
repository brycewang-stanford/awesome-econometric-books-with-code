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
# # Chapter 7 — Quantile Regression
#
# Joshua Angrist and Jörn-Steffen Pischke, *Mostly Harmless Econometrics*
# (2009), Chapter 7, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch07.do`](stata/ch07.do) runs the same analysis in
# Stata; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Data: the 1980, 1990 and 2000 census extracts of Angrist, Chernozhukov
# and Fernández-Val (2006), and the JTPA experiment (Abadie, Angrist and
# Imbens 2002), both from the Angrist Data Archive. The quantile treatment
# effects of Table 7.2.1 (Abadie's kappa-weighted estimator, Matlab code
# only) are not covered.
#
# Original code for this chapter: [`AAI2002/`](original/AAI2002/) and
# [`ACF2006/Programs/`](original/ACF2006/Programs/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mhe_data import read_data

# %% [markdown]
# ## Table 7.1.1 — Quantile regression coefficients for schooling in the 1980, 1990, and 2000 censuses
#
# Log weekly wages of U.S.-born Black and white men aged 40–49 on schooling,
# race and a quadratic in potential experience, with sampling weights.
# Stata (the community code's loop; with `pweight`s, `qreg` reports robust
# standard errors):
# ```stata
# summ logwk
# foreach tau of numlist 10 25 50 75 90 {
#     qreg logwk educ black exper exper2 [pweight = perwt], q(`tau')
# }
# regress logwk educ black exper exper2 [pweight = perwt]
# ```

# %%
rows = {}
for year in ["80", "90", "00"]:
    c = read_data(f"census{year}.dta")
    globals()[f"ex7_1_1_{year}_n"] = len(c)
    globals()[f"ex7_1_1_{year}_mean"] = c.logwk.mean()
    globals()[f"ex7_1_1_{year}_sd"] = c.logwk.std()
    row = {"Obs": len(c), "Mean": round(c.logwk.mean(), 2), "SD": round(c.logwk.std(), 2)}
    for tau in [10, 25, 50, 75, 90]:
        q = sp.qreg(c, "logwk ~ educ + black + exper + exper2", quantile=tau / 100,
                    weights="perwt", vce="robust")
        globals()[f"ex7_1_1_{year}_q{tau}"] = q
        row[f"q{tau}"] = f"{q.params['educ']:.3f} ({q.std_errors['educ']:.3f})"
    ols = sp.regress("logwk ~ educ + black + exper + exper2", data=c, weights="perwt",
                     weights_as="sampling", robust="hc1")
    globals()[f"ex7_1_1_{year}_ols"] = ols
    # sp.regress reports no root MSE; Stata's e(rmse) with pweights is
    # sqrt(sum w e^2 / (N - k)) with the weights scaled to sum to N
    w = c.perwt * len(c) / c.perwt.sum()
    globals()[f"ex7_1_1_{year}_rmse"] = np.sqrt((w * np.asarray(ols.residuals(), dtype=float) ** 2).sum() / (len(c) - 5))
    row["OLS"] = f"{ols.params['educ']:.3f} ({ols.std_errors['educ']:.3f})"
    row["Root MSE"] = round(globals()[f"ex7_1_1_{year}_rmse"], 2)
    rows["19" + year if year != "00" else "2000"] = row
print(pd.DataFrame(rows).T)

# %% [markdown]
# In 1980 the return to schooling is about 0.07 at every quantile. By 2000
# it is 0.09 at the 10th percentile and 0.16 at the 90th: schooling raises
# within-group inequality as well as the average wage.
#
# ## Table 7.2.1 — Quantile regression estimates of training effects in the JTPA experiment (men)
#
# Earnings of men on training status, with and without the covariates of
# Abadie, Angrist and Imbens (2002). The book's standard errors come from the
# authors' kernel-based Matlab routine; here both programs use Stata's
# default `qreg` standard errors. Stata:
# ```stata
# reg earnings training `x'
# foreach tau of numlist 15 25 50 75 85 {
#     qreg earnings training `x', q(`tau')
#     qreg earnings training, q(`tau')
# }
# ```

# %%
jt = read_data("jtpa.raw")
jt = jt[jt.male == 1]
x = " + ".join(["hsorged", "black", "hispanic", "married", "wkless13", "class_tr", "ojt_jsa",
                "age2225", "age2629", "age3035", "age3644", "age4554", "f2sms"])
ex7_2_1_ols = sp.regress(f"earnings ~ training + {x}", data=jt)


def check_function(u, tau):
    """Koenker and Bassett's objective, the sum of u (tau - 1[u < 0])."""
    return float((u * (tau - (u < 0))).sum())


row = {"OLS": f"{ex7_2_1_ols.params['training']:,.0f} ({ex7_2_1_ols.std_errors['training']:,.0f})"}
for tau in [15, 25, 50, 75, 85]:
    q = sp.qreg(jt, f"earnings ~ training + {x}", quantile=tau / 100)
    globals()[f"ex7_2_1_q{tau}"] = q
    nox = sp.qreg(jt, "earnings ~ training", quantile=tau / 100)
    globals()[f"ex7_2_1_q{tau}_nox"] = nox
    globals()[f"ex7_2_1_q{tau}_nox_obj"] = check_function(jt.earnings - nox.params["Intercept"]
                                                          - nox.params["training"] * jt.training, tau / 100)
    row[f"{tau / 100:.2f}"] = f"{q.params['training']:,.0f} ({q.std_errors['training']:,.0f})"
print(pd.Series(row, name="effect of training"))

# %% [markdown]
# Training raises earnings at every quantile, by about 1,200 dollars at the
# 15th percentile and 4,400–4,800 at the median and above (book: 1,187,
# 2,510, 4,420, 4,678, 4,806). These are effects of *training status*,
# which is not randomly assigned; the book's quantile treatment effects use
# the random offer of training as an instrument.

# %%
_nonunique = ("Without covariates the quantile regression is the difference of two group quantiles; "
              "tau x (number of trainees) is an integer, so every value between two adjacent order "
              "statistics minimizes the check function (Stata: 'alternate solutions exist'). Stata and "
              "StatsPAI pick different ends (Stata the upper one at 0.25 and 0.5, the lower one at 0.75); the check function at each program's own solution is compared "
              "as ex7_2_1_q*_nox_obj. Standard errors agree to 1e-15.")
PARITY_OBJECTIVE = {f"ex7_2_1_q{t}_nox": f"ex7_2_1_q{t}_nox_obj" for t in (25, 50, 75)}
PARITY_NOTES = {f"ex7_2_1_q{t}_nox": _nonunique for t in (25, 50, 75)}
