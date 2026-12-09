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
# # Chapter 3 — Single-equation GMM: returns from schooling
#
# Hayashi, *Econometrics* (2000), Section 3.9 and the empirical exercise of
# Chapter 3, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Griliches's (1976) wage equation on the Blackburn–Neumark extract of the
# NLS Young Men (758 men, first interview 1966–1973).
# Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R (hayashir vignette) / Stata | StatsPAI |
# |---|---|
# | `lm()` / `regress` | `sp.regress` |
# | `AER::ivreg(y ~ x | z)` / `ivregress 2sls` | `sp.iv("y ~ (x ~ z) + w", small=False)` |
# | `ivregress gmm` (two-step, robust weight) | `sp.iv(..., method="gmm", small=False)` |
# | `ivregress liml` | `sp.iv(..., method="liml", small=False)` |
# | `estat overid` (Sargan) | `sp.estat(fit, "overid")` |
#
# **The book's specification.** The wage equation of Table 3.2 has
# schooling `S`, `IQ`, experience, tenure, `RNS`, `SMSA` and year dummies;
# `IQ` is instrumented by mother's education `MED`, `KWW`, `AGE` and the
# marriage dummy `MRT`. With these the Sargan statistic is 87.655, as in
# the book. The hayashir vignette estimates a different equation (age,
# age squared and marital status as regressors, no year dummies, `KWW` and
# `MED` as instruments); its three models are kept as `sec3_9_vig1`–`vig3`.
#
# The exercise also asks for efficient two-step GMM with Hansen's $J$,
# LIML, and a test of whether schooling is predetermined. The $C$
# statistic is computed two ways: as the difference of the two $J$
# statistics, each from its own efficient GMM fit (`ex3_1_c`), and as
# Hayashi defines it, both from the full model's estimate of $S$
# (`ex3_1_c_orthog`, StatsPAI 1.48.0's `sp.c_statistic`, Stata's `ivreg2,
# orthog()`); the two agree asymptotically.
#
# Original code for this chapter:
# [`chapter-03.Rmd`](original/vignettes/chapter-03.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from hy_data import read
from hyfit import scalars, summ

g = read("griliches")
g["age2"] = g["age"] ** 2
# Year dummies (1966 the base), named as in the Stata run so that the terms pair by name
YEARS = [67, 68, 69, 70, 71, 73]
for y in YEARS:
    g[f"y{y}"] = (g["year"] == y).astype(float)

# %% [markdown]
# ## Table 3.1 — means and standard deviations
# Stata: `summarize rns married lives_metro mothers_educ iq kww year age education experience tenure log_wage`

# %%
sec3_9_summ = summ(g, ["southern_residence", "married", "lives_metro", "mothers_educ", "iq_score",
                       "kww_score", "year", "age", "education", "experience", "tenure", "log_wage"])
sec3_9_corr = float(np.corrcoef(g["iq_score"], g["education"])[0, 1])
sec3_9_corr

# %% [markdown]
# ## Table 3.2 — OLS without and with IQ, 2SLS
# Stata: `regress log_wage education experience tenure rns smsa y67-y73`;
# the same with `iq_score` after `education`;
# `ivregress 2sls log_wage education (iq_score = mothers_educ kww_score age married) ... y67-y73`;
# `estat overid`

# %%
X = "experience + tenure + southern_residence + lives_metro + " + " + ".join(f"y{y}" for y in YEARS)
Z = "mothers_educ + kww_score + age + married"
sec3_9_ols1 = sp.regress(f"log_wage ~ education + {X}", data=g)
sec3_9_ols2 = sp.regress(f"log_wage ~ education + iq_score + {X}", data=g)
sec3_9_2sls = sp.iv(f"log_wage ~ education + (iq_score ~ {Z}) + {X}", data=g, small=False)
print(sec3_9_2sls.summary())
sec3_9_sargan = sp.estat(sec3_9_2sls, "overid", print_results=False)
sec3_9_sargan["statistic"]

# %% [markdown]
# ## Exercise — robust 2SLS, efficient GMM and Hansen's J, LIML
# Stata: `ivregress 2sls ..., vce(robust)`; `ivregress gmm ...`,
# `estat overid`; `ivregress liml ...`

# %%
ex3_1_2sls_robust = sp.iv(f"log_wage ~ education + (iq_score ~ {Z}) + {X}", data=g,
                          robust="robust", small=False)
ex3_1_gmm = sp.iv(f"log_wage ~ education + (iq_score ~ {Z}) + {X}", data=g,
                  method="gmm", small=False)
ex3_1_j = float(ex3_1_gmm.diagnostics["Hansen J statistic"])
ex3_1_liml = sp.iv(f"log_wage ~ education + (iq_score ~ {Z}) + {X}", data=g,
                   method="liml", small=False)
print(ex3_1_gmm.summary())

# %% [markdown]
# ## Exercise — is schooling predetermined? The C statistic
# Treat `education` as endogenous as well (the same four excluded
# instruments for two endogenous regressors: two overidentifying
# restrictions instead of three) and take the difference of the $J$
# statistics, a $\chi^2(1)$ under the null that schooling is predetermined.
# Stata: `ivregress gmm log_wage (education iq_score = ...) ...`, `estat overid`

# %%
ex3_1_gmm_s = sp.iv(f"log_wage ~ (education + iq_score ~ {Z}) + {X}", data=g,
                    method="gmm", small=False)
ex3_1_c = ex3_1_j - float(ex3_1_gmm_s.diagnostics["Hansen J statistic"])
ex3_1_c

# %% [markdown]
# Hayashi's own C statistic (Section 3.6) evaluates both J statistics with the
# $\hat S$ of the full model, so it cannot be negative. StatsPAI 1.48.0 has it
# as `sp.c_statistic` (`ivreg2 ..., orthog()`), here robust, with `education`
# the instrument under test.
# Stata: `ivreg2 log_wage education (iq_score = ...) ..., gmm2s robust orthog(education)`

# %%
cs = sp.c_statistic(ex3_1_2sls_robust, "education")
ex3_1_c_orthog = cs.statistic
cs.statistic, cs.df, cs.pvalue

# %% [markdown]
# ## The hayashir vignette's three models
# Stata: `regress log_wage education experience tenure rns smsa age age2 married`;
# with `iq_score`; `ivregress 2sls ... (iq_score = kww_score mothers_educ)`

# %%
V = "experience + tenure + southern_residence + lives_metro + age + age2 + married"
sec3_9_vig1 = sp.regress(f"log_wage ~ education + {V}", data=g)
sec3_9_vig2 = sp.regress(f"log_wage ~ education + iq_score + {V}", data=g)
sec3_9_vig3 = sp.iv(f"log_wage ~ education + (iq_score ~ kww_score + mothers_educ) + {V}",
                    data=g, small=False)
