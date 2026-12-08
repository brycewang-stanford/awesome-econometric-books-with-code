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
# # Chapter 2 — Review of random variables: normal areas, quantiles and Value-at-Risk
#
# Zivot, *Introduction to Computational Finance and Financial Econometrics
# with R*, Chapter 2. Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# | R | Python | Stata |
# |---|---|---|
# | `pnorm(x, mean, sd)`, `qnorm(p, mean, sd)` | `scipy.stats.norm.cdf`, `.ppf` | `normal()`, `invnormal()` |
# | `qt(p, df)`, `pt(x, df)` | `scipy.stats.t.ppf`, `.cdf` | `invt(df, p)`, `t(df, x)` |
# | `pmvnorm(lower, upper)` (mvtnorm) | `scipy.stats.multivariate_normal.cdf` | `binormal()` |
#
# The chapter has no data: it evaluates distribution functions at the
# numbers typed into the code, so StatsPAI has nothing to estimate here and
# the check is SciPy against Stata. The numbers are the book's.
#
# **Not covered.** The plots of densities, the bivariate normal surface
# (`persp`), and the solution exercises that only draw curves.
#
# Original code for this chapter:
# [`ch02-Review-of-Random-Variables.R`](original/ch02-Review-of-Random-Variables.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
from scipy import stats
from zcffit import scalars, vector

N = stats.norm

# %% [markdown]
# ## 2.1.5 — Areas under the standard normal curve; the general normal distribution
#
# ```r
# pnorm(-2); pnorm(2) - pnorm(-1); pnorm(1) - pnorm(-1); pnorm(2) - pnorm(-2); pnorm(3) - pnorm(-3)
# pnorm(-0.5, 0.01, 0.1); pnorm(0, 0.01, 0.1); 1 - pnorm(0.5, 0.01, 0.1); 1 - pnorm(1, 0.01, 0.1)
# qnorm(c(0.01, 0.05, 0.95, 0.99), mean=0.01, sd=0.10); pnorm(-0.1, 0.02, 0.1); pnorm(-0.1, 0.01, 0.05)
# ```

# %%
ex2_1_areas = scalars(a1=N.cdf(-2), a2=N.cdf(2) - N.cdf(-1), a3=N.cdf(1) - N.cdf(-1),
                      a4=N.cdf(2) - N.cdf(-2), a5=N.cdf(3) - N.cdf(-3))
ex2_1_general = scalars(p1=N.cdf(-0.5, 0.01, 0.1), p2=N.cdf(0, 0.01, 0.1), p3=1 - N.cdf(0.5, 0.01, 0.1),
                        p4=1 - N.cdf(1, 0.01, 0.1),
                        **vector("q", N.ppf([0.01, 0.05, 0.95, 0.99], 0.01, 0.10)),
                        p5=N.cdf(-0.1, 0.02, 0.1), p6=N.cdf(-0.1, 0.01, 0.05))
ex2_1_general

# %% [markdown]
# ## 2.1.6.8 — Student's t quantiles and tail areas
#
# ```r
# v = c(1, 2, 5, 10, 60, 100, Inf); qt(0.01, df=v); pt(-3, df=v)
# ```

# %%
v = [1, 2, 5, 10, 60, 100, np.inf]
ex2_1_t = scalars(**vector("q", [stats.t.ppf(0.01, k) for k in v]),
                  **vector("p", [stats.t.cdf(-3, k) for k in v]))
ex2_1_t

# %% [markdown]
# ## 2.1.8 — Value-at-Risk for simple and continuously compounded returns
#
# ```r
# q.01.R = mu.R + sd.R*qnorm(0.01); VaR.01 = -q.01.R*w0          # mu = 0.05, sd = 0.10, w0 = 10000
# q.01.R = exp(mu.r + sd.r*qnorm(0.01)) - 1; VaR.01 = -q.01.R*w0  # cc returns
# ```

# %%
mu, sd, w0 = 0.05, 0.10, 10000
ex2_1_var = scalars(var01=-(mu + sd * N.ppf(0.01)) * w0, var05=-(mu + sd * N.ppf(0.05)) * w0,
                    var01cc=-(np.exp(mu + sd * N.ppf(0.01)) - 1) * w0,
                    var05cc=-(np.exp(mu + sd * N.ppf(0.05)) - 1) * w0)
ex2_1_var

# %% [markdown]
# ## 2.2.2 — A bivariate normal probability
#
# ```r
# pmvnorm(lower=c(-1, -1), upper=c(1, 1))   # independent standard normals
# ```

# %%
F = stats.multivariate_normal(mean=[0, 0], cov=np.eye(2)).cdf
ex2_2_bvn = float(F([1, 1]) - F([-1, 1]) - F([1, -1]) + F([-1, -1]))
ex2_2_bvn

# %% [markdown]
# ## 2.6 — Solutions to selected problems
#
# ```r
# 1 - pnorm(0.10, 0.05, 0.10); pnorm(-0.10, 0.05, 0.10); pnorm(0.15, ...) - pnorm(-0.05, ...)
# qnorm(c(0.01, 0.05, 0.95, 0.99), 0.05, 0.10)
# VaR.05 = W0*qnorm(0.05, 0.04, 0.09); VaR.05 = W0*(exp(qnorm(0.05, 0.04, 0.09)) - 1)
# VaR.05.12 = W0*(exp(qnorm(0.05, 12*0.04, sqrt(12)*0.09)) - 1)
# RA = (41.29 - 38.23)/38.23; ...; (1 + R.e)*(1 + R.uk) - 1
# ```

# %%
mx, sx, W0 = 0.05, 0.10, 100000
ex2_6_normal = scalars(p1=1 - N.cdf(0.10, mx, sx), p2=N.cdf(-0.10, mx, sx),
                       p3=N.cdf(0.15, mx, sx) - N.cdf(-0.05, mx, sx),
                       **vector("q", N.ppf([0.01, 0.05, 0.95, 0.99], mx, sx)))
m, s = 0.04, 0.09
ex2_6_var = scalars(var05=W0 * N.ppf(0.05, m, s), var01=W0 * N.ppf(0.01, m, s),
                    var05cc=W0 * (np.exp(N.ppf(0.05, m, s)) - 1), var01cc=W0 * (np.exp(N.ppf(0.01, m, s)) - 1),
                    var05y=W0 * (np.exp(N.ppf(0.05, 12 * m, np.sqrt(12) * s)) - 1),
                    var01y=W0 * (np.exp(N.ppf(0.01, 12 * m, np.sqrt(12) * s)) - 1))
RA, RC = (41.29 - 38.23) / 38.23, (41.74 - 41.11) / 41.11
Rp = 0.8 * RA + 0.2 * RC
Re, Ruk = (1.3 - 1.5) / 1.5, (45 - 40) / 40
ex2_6_returns = scalars(RA=RA, RC=RC, rA=np.log1p(RA), rC=np.log1p(RC), RCtot=(41.74 + 0.10 - 41.11) / 41.11,
                        DY=0.10 / 41.11, RAann=(1 + RA) ** 12 - 1, rAann=np.log((1 + RA) ** 12), Rp=Rp,
                        rp=np.log1p(Rp), Re=Re, Ruk=Ruk, Rus=(58.5 - 60) / 60, Rusd=(1 + Re) * (1 + Ruk) - 1)
ex2_6_returns
