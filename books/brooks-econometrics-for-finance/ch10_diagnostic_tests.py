# %% [markdown]
# # Chapter 10 — Diagnostic testing
#
# *Python Guide*, Chapter 10: the APT-style regression of Chapter 7 put
# through the classical diagnostics. Stata reference: [`stata/ch10.do`](stata/ch10.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `estat hettest, rhs iid` | `sp.estat(fit, "hettest", rhs=True)` |
# | `regress ..., vce(robust)` | `sp.regress(..., robust="hc1")` |
# | `estat dwatson`, `estat bgodfrey, lags(10)` | `sp.estat(fit, "dwatson")`, `sp.estat(fit, "bgodfrey", lags=10)` |
# | `newey ..., lag(6)` | `sp.regress(..., robust="newey", hac_lags=6)` |
# | `estat ovtest` | `sp.estat(fit, "reset", powers=4)` |
# | Chow test | `sp.chow_test(df, y, x, break_point=..., time=...)` |
# | `estat sbcusum, ols` | `sp.cusum_test(df, y, x, method="ols")` |
#
# Original code for this chapter:
# [`src/chapter-10-diagnostic-tests/`](original/src/chapter-10-diagnostic-tests/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import bf_data
from bffit import coefs, scalars, vector

# %%
data = bf_data.macro().dropna()
X = ["ersandp", "dprod", "dcredit", "dinflation", "dmoney", "dspread", "rterm"]
APT = "ermsoft ~ " + " + ".join(X)
fit = sp.regress(APT, data=data)

# %% [markdown]
# ## 10.1 Heteroscedasticity
#
# statsmodels' `het_breuschpagan`, which the guide calls, is the Koenker
# (studentised) form, n R² of the squared residuals on the regressors:
# Stata's `estat hettest, rhs iid`. Its F form is `estat hettest, rhs fstat`.

# %%
bp = sp.estat(fit, "hettest", rhs=True, print_results=False)
bpf = sp.estat(fit, "hettest", rhs=True, version="fstat", print_results=False)
sec10_1_bp = scalars(lm=bp["statistic"], lm_p=bp["pvalue"], f=bpf["statistic"], f_p=bpf["pvalue"])
print(sec10_1_bp)

# %% [markdown]
# ## 10.2 White's heteroscedasticity-robust standard errors

# %%
sec10_2_hc1 = sp.regress(APT, data=data, robust="hc1")
print(sec10_2_hc1.summary())

# %% [markdown]
# ## 10.3 Autocorrelation: Durbin–Watson and Breusch–Godfrey

# %%
dw = sp.estat(fit, "dwatson", print_results=False)
bg = sp.estat(fit, "bgodfrey", lags=10, print_results=False)
sec10_3_dw = dw["statistic"]
sec10_3_bg = scalars(lm=bg["statistic"], p=bg["pvalue"])
print(dw["statistic"], bg["statistic"], bg["pvalue"])

# %% [markdown]
# ## 10.4 Newey–West standard errors (6 lags)
#
# The guide's `cov_type="HAC"` with `use_correction=True` scales by
# n / (n − k), as Stata's `newey` does.

# %%
sec10_4_newey = sp.regress(APT, data=data, robust="newey", hac_lags=6)
print(sec10_4_newey.summary())

# %% [markdown]
# ## 10.5 Non-normality
#
# Jarque–Bera from the moment skewness and kurtosis of the residuals.

# %%
nm = sp.estat(fit, "normality", print_results=False)
sec10_5_jb = scalars(jb=nm["jarque_bera"], skew=nm["skewness"], kurt=nm["excess_kurtosis"] + 3)
print(nm)
plt.hist(fit.residuals(), 20, edgecolor="black")
plt.xlabel("Residuals")
plt.show()

# %% [markdown]
# ## 10.6 Dummy variables for the two largest outliers

# %%
resid = pd.Series(np.asarray(fit.residuals()), index=data.index)
print(resid.nsmallest(2))
data["APR00DUM"] = (data.index == "2000-04-01").astype(float)
data["DEC00DUM"] = (data.index == "2000-12-01").astype(float)
sec10_6_dummies = sp.regress(APT + " + APR00DUM + DEC00DUM", data=data)
print(sec10_6_dummies.summary())

# %% [markdown]
# ## 10.7 Multicollinearity: correlations of the factors

# %%
F = ["dprod", "dcredit", "dinflation", "dmoney", "dspread", "rterm"]
corr = data[F].corr()
print(corr)
sec10_7_corr = scalars(**{f"r{i + 1}{j + 1}": corr.iloc[i, j] for i in range(6) for j in range(i)})

# %% [markdown]
# ## 10.8 RESET
#
# `reset_ramsey(results, degree=4)` adds the squares, cubes and fourth
# powers of the fitted values, as `estat ovtest` does.

# %%
rs = sp.estat(fit, "reset", powers=4, print_results=False)
sec10_8_reset = scalars(f=rs["statistic"], p=rs["pvalue"])
print(rs)

# %% [markdown]
# ## 10.9 Parameter stability
#
# ### The guide's Chow test
#
# The guide splits the sample with `data[:'1996-01-01']` and
# `data['1996-01-01':]`; both slices include January 1996, and it uses
# `df_model` = 7 as the number of parameters. Its statistic is reproduced
# as written; `sp.chow_test` gives the textbook test (January 1996 starts
# the second regime, k = 8).

# %%
def rss(d):
    f = sp.regress(APT, data=d)
    return float((np.asarray(f.residuals()) ** 2).sum()), len(d)


r, n = rss(data)
r1, n1 = rss(data[:"1996-01-01"])
r2, n2 = rss(data["1996-01-01":])
K = 7
sec10_9_chow_guide = ((r - (r1 + r2)) / K) / ((r1 + r2) / (n1 + n2 - 2 * K))
print("guide's statistic", sec10_9_chow_guide)
ch = sp.chow_test(data.reset_index(), "ermsoft", X, break_point=pd.Timestamp("1996-01-01"), time="Date")
sec10_9_chow = scalars(f=ch["statistic"], p=ch["pvalue"])
print(ch["statistic"], ch["pvalue"])

# %% [markdown]
# ### OLS-CUSUM (Ploberger–Krämer)
#
# statsmodels' `breaks_cusumolsresid(resid, ddof=df_model)` divides the
# residual sum of squares by n − 7; `estat sbcusum, ols` and
# `sp.cusum_test(method="ols")` by n − k = n − 8.

# %%
cu = sp.cusum_test(data, "ermsoft", X, method="ols")
sec10_9_cusum = cu["statistic"]
print(cu["statistic"], cu["p_value"])

# %% [markdown]
# ### Recursive estimates of the `ersandp` coefficient
#
# Regression *i* uses the first *i* + 11 observations, *i* = 0, ..., 372.

# %%
rec = []
for i in range(373):
    f = sp.regress(APT, data=data.iloc[: i + 11])
    rec.append((f.params["ersandp"], f.std_errors["ersandp"]))
rec = pd.DataFrame(rec, columns=["coeff", "se"], index=data.index[:-10])
sec10_9_recursive = coefs(rec["coeff"].to_numpy(), rec["se"].to_numpy(),
                          names=[f"b{i + 11}" for i in range(373)])
plt.plot(rec["coeff"], label="ersandp")
plt.plot(rec["coeff"] + 2 * rec["se"], ls="--")
plt.plot(rec["coeff"] - 2 * rec["se"], ls="--")
plt.legend()
plt.show()
