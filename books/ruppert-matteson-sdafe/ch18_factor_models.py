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
# # Chapter 18 — Factor models and principal components
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 18 (`factor.R`), with StatsPAI.
# Stata reference: [`stata/ch18.do`](stata/ch18.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `prcomp(X)` (covariance matrix) | `sp.pca(X, covariance=True)` | `pca X, covariance` |
# | `lm(cbind(ge, ibm, mobil) ~ Mkt.RF + SMB + HML)` | one `sp.regress` per stock | one `regress` per stock |
# | `factanal(X, 4)` (maximum likelihood) | `sp.factor(X, method="ml", n_factors=4)` | `factor X, ml factors(4)` |
#
# The principal components are compared through their variances (the
# eigenvalues, R's `sdev^2`), which do not depend on the sign of each
# component. The factor analysis is compared through the uniquenesses,
# which do not depend on the rotation.
#
# **Not covered.** The macroeconomic factor model of the Berndt returns
# (its factors are residuals of `ar()`, a Yule–Walker VAR whose order R
# picks by AIC), `covRob`, the cross-sectional factor model plots.
#
# Original code for this chapter: [`factor.R`](original/factor.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from sd_data import frame
from sdfit import scalars

warnings.filterwarnings("ignore")

PARITY_NOTES = {
    "ex18_5_fa": "StatsPAI difference: the likelihood has several local maxima with Heywood cases (uniquenesses at "
                 "0); sp.factor stops at one with discrepancy F = 0.01211 (ENERGY and GOLD at its lower bound "
                 "0.005), while a better one exists under the same bound, F = 0.008365 (GOLD and WATER at 0.005). "
                 "Stata's factor, ml with protect(50) finds that better maximum (unbounded: GOLD and WATER at 7e-7 "
                 "and 5e-6, F = 0.008306)",
}


def pca_eig(X):
    e = sp.pca(X, covariance=True).eigenvalues["eigenvalue"].to_numpy(float)
    return scalars(**{f"ev{i + 1}": v for i, v in enumerate(e)})


# %% [markdown]
# ## Treasury yields: principal components of the daily changes

# %%
ty = frame("treasury_yields").iloc[:, 1:12]
ex18_1_yields = pca_eig(ty.diff().dropna())
ex18_1_yields

# %% [markdown]
# ## Equity funds and the Dow Jones 30 stocks

# %%
eq = frame("equityFunds").iloc[:, 1:9]
ex18_2_equity = pca_eig(eq)
dj = frame("DowJones30").iloc[:, 1:31]
ex18_3_dow = pca_eig(dj)
ex18_2_equity, ex18_3_dow

# %% [markdown]
# ## Fama–French three-factor regressions of GE, IBM and Mobil (monthly excess returns, in percent)

# %%
ff = frame("FamaFrench_mon_69_98")
crsp = frame("CRSPmon")
d = ff[["Mkt_RF", "SMB", "HML"]].copy()
for k in ["ge", "ibm", "mobil"]:
    d[k] = 100 * crsp[k] - ff.RF
ex18_4_ge, ex18_4_ibm, ex18_4_mobil = (sp.regress(f"{k} ~ Mkt_RF + SMB + HML", d) for k in ["ge", "ibm", "mobil"])
E = pd.DataFrame({k: np.asarray(f.residuals(), float) for k, f in
                  zip(["ge", "ibm", "mobil"], [ex18_4_ge, ex18_4_ibm, ex18_4_mobil])})
c = sp.pwcorr(E, output="dataframe")
ex18_4_rescor = scalars(ge_ibm=c.loc["ge", "ibm"], ge_mobil=c.loc["ge", "mobil"], ibm_mobil=c.loc["ibm", "mobil"])
ex18_4_ge.summary(), ex18_4_rescor

# %% [markdown]
# The covariance matrix of the three stocks implied by the factor model,
# $B \Sigma_F B' + D$, with $D$ the residual variances on n - 4 degrees
# of freedom:

# %%
n = len(d)
B = np.vstack([f.params[["Mkt_RF", "SMB", "HML"]].to_numpy(float) for f in [ex18_4_ge, ex18_4_ibm, ex18_4_mobil]])
SF = d[["Mkt_RF", "SMB", "HML"]].cov().to_numpy()
D = np.diag(E.var().to_numpy() * (n - 1) / (n - 4))
C = B @ SF @ B.T + D
names = ["ge", "ibm", "mobil"]
ex18_4_cov = scalars(**{f"cov_{names[i]}_{names[j]}": C[i, j] for i in range(3) for j in range(i + 1)})
ex18_4_cov

# %% [markdown]
# ## Equity funds: maximum-likelihood factor analysis with four factors

# %%
fa = sp.factor(eq, method="ml", n_factors=4)
ex18_5_fa = scalars(**{f"psi_{k}": v for k, v in fa.uniqueness.items()})
ex18_5_fa
