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
# # Chapter 11 — Parametric fits and the empirical distribution (Figures 11.2, 11.3)
#
# Hansen, *Probability and Statistics for Economists*, Figures 11.2 and
# 11.3: the normal, gamma, lognormal and Student t densities fitted to the
# wages of Chapter 10 (married white men, 20 years of experience) with the
# method-of-moments estimates of `chapter10.R`, and the empirical
# distribution and quantile functions of the wages of Chapter 6 (married
# Black women, 12 years of experience). Programs `figure11_2.R`,
# `figure11_3.R`; do-file [`stata/ch11.do`](stata/ch11.do).
#
# Original code for this chapter: the figure programs
# [`figure11_*.R`](original/) ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hps_data import cps
from hpsfit import series
from scipy.special import gammaln

warnings.filterwarnings("ignore")

d = cps()
mwm = d[(d.race == 1) & (d.marital <= 2) & (d.female == 0) & (d.experience == 20)]
mbf = d[(d.race == 2) & (d.marital <= 2) & (d.female == 1) & (d.experience == 12)]

# %% [markdown]
# ## Figure 11.2 — Fitted parametric densities
#
# ```r
# f1 <- dnorm(x, m, s)
# f2 <- (x^(alpha-1))*exp(-x/beta)/gamma(alpha)/(beta^alpha)
# f3 <- exp(-((log(x)-m2)^2)/2/v2)/x/sqrt(2*pi*v2)
# f4 <- ((((x-m)^2)/r/v2t+1)^(-r1))*gamma(r1)/sqrt(r*pi*v2t)/gamma(r/2)
# ```
# The moments come from `sp.sumstats`; the densities are the closed forms of
# the program, evaluated at 10, 20, …, 80 dollars.

# %%
st = sp.sumstats(mwm, vars=["wage", "lwage"], output="numeric", stats=["mean", "sd", "variance"])
m, s, v = st.loc["wage", "Mean"], st.loc["wage", "Std. Dev."], st.loc["wage", "Variance"]
m2, v2 = st.loc["lwage", "Mean"], st.loc["lwage", "Variance"]
alpha, beta = m ** 2 / v, v / m
w = mwm.wage.to_numpy()
mu4 = np.mean((w - m) ** 4)
v2t = mu4 * v / (2 * mu4 - 3 * v ** 2)
r = (4 * mu4 - 6 * v ** 2) / (mu4 - 3 * v ** 2)
r1 = (r + 1) / 2
x = np.arange(10, 81, 10.0)
f1 = np.exp(-0.5 * ((x - m) / s) ** 2) / (s * np.sqrt(2 * np.pi))
f2 = np.exp((alpha - 1) * np.log(x) - x / beta - gammaln(alpha) - alpha * np.log(beta))
f3 = np.exp(-((np.log(x) - m2) ** 2) / 2 / v2) / x / np.sqrt(2 * np.pi * v2)
f4 = np.exp(-r1 * np.log((x - m) ** 2 / r / v2t + 1) + gammaln(r1) - gammaln(r / 2)) / np.sqrt(r * np.pi * v2t)
ex11_2_normal, ex11_2_gamma = series(f1, "f"), series(f2, "f")
ex11_2_lognormal, ex11_2_t = series(f3, "f"), series(f4, "f")
print(pd.DataFrame({"normal": f1, "gamma": f2, "lognormal": f3, "t": f4}, index=x))

fig, ax = plt.subplots(figsize=(5, 3))
g = np.linspace(0.5, 100, 400)
ax.plot(g, np.exp(-0.5 * ((g - m) / s) ** 2) / (s * np.sqrt(2 * np.pi)), label="normal")
ax.plot(g, np.exp((alpha - 1) * np.log(g) - g / beta - gammaln(alpha) - alpha * np.log(beta)), label="gamma")
ax.plot(g, np.exp(-((np.log(g) - m2) ** 2) / 2 / v2) / g / np.sqrt(2 * np.pi * v2), label="lognormal")
ax.legend()
plt.show()

# %% [markdown]
# ## Figure 11.3 — Empirical distribution and quantile functions
#
# The order statistics of the 20 wages (the jumps of the EDF), and quantiles
# of the EDF at 10 %, 25 %, 50 %, 75 % and 90 % (R's type 7,
# `sp.sumstats(percentile_method="linear")`).

# %%
ex11_3_order = series(np.sort(mbf.wage.to_numpy()), "w")
q = sp.sumstats(mbf, vars=["wage"], output="numeric", stats=["p10", "p25", "median", "p75", "p90"],
                percentile_method="linear").loc["wage"]
ex11_3_quantiles = series(q.to_numpy(), "q")
print(q)
