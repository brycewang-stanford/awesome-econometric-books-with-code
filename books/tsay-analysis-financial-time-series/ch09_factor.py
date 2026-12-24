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
# # Chapter 9 — Principal component analysis and factor models
#
# Tsay, *Analysis of Financial Time Series*, 3rd ed. (Wiley 2010), Chapter 9,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `lm(rtn ~ sp5)` (market model) | `sp.regress` | `regress` |
# | `princomp(x)`, `princomp(x, cor=T)` | `sp.pca(x, covariance=True)`, `sp.pca(x)` | `pca ..., covariance`, `pca` |
# | `factanal(x, 2)` | `sp.factor(x, method="ml", n_factors=2)` | `factor ..., ml factors(2)` |
#
# **How these numbers compare with the book's.** The regressions and the
# principal components of the correlation matrix are the book's. `princomp`
# divides the covariance matrix by n, `pca` and `sp.pca` by n − 1, so the
# eigenvalues of the covariance matrix differ from the book's by the factor
# n/(n − 1); the proportions and the eigenvectors are the same. Eigenvectors
# are defined up to sign: every side's are reported here with the sign that
# makes the largest element positive. Of the factor analysis the uniquenesses
# are compared (they do not depend on the rotation); the book shows the
# varimax-rotated loadings.
#
# **Not covered.** The macroeconomic factor model of Section 9.2.2 and the
# BARRA fundamental factor model of Section 9.3, whose data files
# (`m-cpice16-dp7503.txt`, `m-barra-9003.txt`) the chapter scripts do not
# use; the asymptotic principal component analysis of Section 9.6. Plots.
#
# Chapter 9 has no code on the book's page
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from af_data import read
from affit import pca_fit, scalars, sign_fix, matrix_fit

PARITY_NOTES = {
    "sec9_5_factor_bonds": "a Heywood case, a convention and not a StatsPAI problem: sp.factor bounds the uniquenesses "
                           "below at 0.005, as R's factanal does (it gives StatsPAI's uniquenesses to 1e-6), and the "
                           "5-year bond's uniqueness sits on that bound; Stata's factor, ml lets it go to 1e-6 (and "
                           "reaches a slightly lower discrepancy, 0.01116 against 0.01351), which moves the other "
                           "four by up to 1.4%",
}

# %% [markdown]
# ## 9.2 — The single-factor market model (Table 9.1)
#
# Monthly simple returns in percent of 13 stocks and the S&P 500 index,
# January 1990 to December 2003 (`m-fac9003.txt`): the OLS regression of each
# stock on the index.

# %%
fac = read("m-fac9003")
STOCKS = [c for c in fac.columns if c != "sp5"]
for s in STOCKS:
    globals()[f"sec9_2_mkt_{s}"] = sp.regress(f"{s} ~ sp5", data=fac)
table = pd.DataFrame({s: {"alpha": globals()[f"sec9_2_mkt_{s}"].params["Intercept"],
                          "beta": globals()[f"sec9_2_mkt_{s}"].params["sp5"],
                          "R2": globals()[f"sec9_2_mkt_{s}"].diagnostics["R-squared"]} for s in STOCKS}).T
print(table.round(3))

# %% [markdown]
# ## 9.4 — Principal components of five stock returns (Example 9.2)
#
# Monthly log returns in percent of IBM, Hewlett-Packard, Intel, J.P. Morgan
# and Bank of America, January 1990 to December 2008 (`m-5clog-9008.txt`):
# the principal components of the sample covariance and correlation
# matrices.

# %%
r5 = read("m-5clog-9008")
pc_cov = sp.pca(r5, covariance=True)
sec9_4_pca_cov = pca_fit(pc_cov)
pc_cor = sp.pca(r5)
sec9_4_pca_cor = pca_fit(pc_cor)
print(pc_cov.eigenvalues.round(4), pc_cor.eigenvalues.round(4), sep="\n\n")

# %% [markdown]
# ## 9.5 — Statistical factor analysis of the five stock returns (Example 9.3)
#
# The orthogonal factor model with two factors, by maximum likelihood.

# %%
fa5 = sp.factor(r5, method="ml", n_factors=2)
sec9_5_factor_stocks = scalars(**{f"psi_{s}": fa5.uniqueness[s] for s in r5.columns})
print(pd.concat([fa5.uniqueness.rename("uniqueness"), fa5.loadings], axis=1).round(3))

# %% [markdown]
# ## 9.4 — Principal components of bond returns (`m-bnd.txt`)
#
# Monthly simple excess returns of bonds with maturities of 30, 20, 10, 5 and
# 1 years, January 1942 to December 1999: the principal components of the
# covariance and correlation matrices.

# %%
bnd = read("m-bnd")
pb_cov = sp.pca(bnd, covariance=True)
sec9_4_bnd_pca_cov = pca_fit(pb_cov)
pb_cor = sp.pca(bnd)
sec9_4_bnd_pca_cor = pca_fit(pb_cor)
print(pb_cov.eigenvalues, pb_cor.eigenvalues.round(4), sep="\n\n")

# %% [markdown]
# ## 9.5 — Factor analysis of the bond returns
#
# Two factors by maximum likelihood.

# %%
fab = sp.factor(bnd, method="ml", n_factors=2)
sec9_5_factor_bonds = scalars(**{f"psi_{s}": fab.uniqueness[s] for s in bnd.columns})
print(pd.concat([fab.uniqueness.rename("uniqueness"), fab.loadings], axis=1).round(3))

# %% [markdown]
# The 5-year bond is a Heywood case: its uniqueness is on the lower bound
# 0.005 that `sp.factor` imposes, as R's `factanal` does. Stata's `factor, ml`
# has no such bound and puts it at 1e-6, so the other uniquenesses differ by
# up to 1.4% (`sec9_5_factor_bonds` is ❌ for that reason).
