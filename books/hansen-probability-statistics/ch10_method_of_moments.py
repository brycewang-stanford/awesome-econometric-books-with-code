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
# # Chapter 10 — Method of Moments
#
# Hansen, *Probability and Statistics for Economists*, Chapter 10: moments,
# smooth functions of moments and parametric models fitted by the method of
# moments, on the wages of married white male wage earners with 20 years of
# potential experience (n = 529). The author's program is `chapter10.R`; the
# do-file [`stata/ch10.do`](stata/ch10.do) repeats it.
#
# The book computes its standard errors by hand with the unbiased (n − 1)
# covariance matrix. These numbers are kept as in `chapter10.R` (Ex. 10.1–
# 10.9). Where StatsPAI has an estimator for the same quantity — the mean
# (`sp.ci`), a delta-method transformation (`sp.nlcom`), a just-identified
# GMM problem (`sp.gmm`) — it is used as well and compared with the same
# Stata command (`mean`, `nlcom`, `gmm`).
#
# Original code for this chapter: [`chapter10.R`](original/chapter10.R) and
# the figure programs [`figure10_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from hps_data import cps
from hpsfit import est, scalars, series

warnings.filterwarnings("ignore")

d = cps()
# dat[,11]==1 (white), dat[,12]<=2 (married), dat[,2]==0 (male), experience 20
mwm = d[(d.race == 1) & (d.marital <= 2) & (d.female == 0) & (d.experience == 20)].reset_index(drop=True)
n = len(mwm)
wage, lwage, educ = mwm.wage.to_numpy(), mwm.lwage.to_numpy(), mwm.education.to_numpy()
print(n)

# %% [markdown]
# ## Ex. 10.1 — Means, covariance matrix and standard errors of the means
#
# ```r
# c <- cov(cbind(wage, education)); sewage <- sd(wage)/sqrt(n)
# ```
# ```stata
# mean wage education
# correlate wage education, covariance
# ```

# %%
ci = sp.ci(mwm, ["wage", "education"])
print(ci)
ex10_1 = est(["wage", "education"], ci["mean"], ci["se"])
C = sp.pwcorr(mwm, ["wage", "education"], covariance=True, output="numeric").to_numpy()
ex10_1_cov = scalars(n=n, v_wage=C[0, 0], c_wage_ed=C[0, 1], v_education=C[1, 1])
print(ex10_1_cov.params)

# %% [markdown]
# ## Ex. 10.2 — Moments of wage/100, orders 1–4, with standard errors
#
# ```r
# wwage <- wage/100; mwagem <- colMeans(wwage^(1:4))
# semwagem <- sqrt(colMeans((wagem - mwagem)^2)/(n-1))   # = sd/sqrt(n)
# ```
# ```stata
# mean w1 w2 w3 w4
# ```

# %%
ww = wage / 100
powers = pd.DataFrame({f"w{m}": ww ** m for m in range(1, 5)})
cim = sp.ci(powers, list(powers.columns))
print(cim)
ex10_2 = est(list(powers.columns), cim["mean"], cim["se"])

# %% [markdown]
# ## Ex. 10.3 — Central moments, orders 1–4, with the book's standard errors
#
# The book's standard errors of the central moments are its formula
# (10.x): the variance of $(X-\bar X)^m$ plus the correction for the
# estimated mean, with R's `var` and `cov` (divisor n − 1). No StatsPAI
# function computes central moments with standard errors; this is NumPy.

# %%
cw = ww - ww.mean()
cwm = np.column_stack([cw ** m for m in range(1, 6)])
cm = cwm.mean(axis=0)
cm[0] = ww.mean()
V = np.cov(cwm, rowvar=False)
se2 = np.zeros(4)
se2[0] = ww.var(ddof=1)
se2[1] = (cw ** 2).var(ddof=1)
for m in (3, 4):
    se2[m - 1] = V[m - 1, m - 1] + (m * cm[m - 2]) ** 2 * ww.var(ddof=1) - 2 * m * cm[m - 2] * cm[m]
ex10_3 = est([f"c{m}" for m in range(1, 5)], cm[:4], np.sqrt(se2 / n))
print(ex10_3.params.values, ex10_3.std_errors.values)

# %% [markdown]
# ## Ex. 10.4 — Geometric mean
#
# The geometric mean $\exp(\overline{\log w})$ and its delta-method standard
# error $\hat g\, s_{\log w}/\sqrt n$.
#
# ```stata
# mean lwage
# nlcom (gmean: exp(_b[lwage])), post
# ```

# %%
m_lw = sp.regress("lwage ~ 1", data=mwm)          # the mean, se = s/sqrt(n)
g = sp.nlcom(m_lw, "exp(_b[Intercept])")
ex10_4 = est(["gmean"], [g["estimate"]], [g["se"]])
ex10_4_sd = scalars(sd_lwage=lwage.std(ddof=1))
print(g["estimate"], g["se"])

# %% [markdown]
# ## Ex. 10.5 — Ratio of means, wage / education
#
# The book's asymptotic variance of the ratio (with the n − 1 covariance
# matrix) — what Stata's `mean` followed by `nlcom` gives. Then the same
# ratio from a just-identified GMM fit in which the ratio is a parameter
# (`sp.gmm`, heteroskedasticity-robust, divisor n), against Stata's `gmm`.
#
# ```stata
# mean wage education
# nlcom (ratio: _b[wage]/_b[education])
# gmm (wage - {ratio}*{me}) (education - {me}), onestep winitial(identity) vce(robust)
# ```

# %%
mw, me = wage.mean(), educ.mean()
sw, se_ = wage.std(ddof=1), educ.std(ddof=1)
ratio = mw / me
vr = (sw / me) ** 2 - 2 * C[1, 0] * mw / me ** 3 + (se_ * mw) ** 2 / me ** 4
ex10_5 = scalars(ratio=ratio, vr=vr, se=np.sqrt(vr / n))
print(ex10_5.params)


def ratio_moments(theta, data):
    # parameters (ratio, mean education): E[wage] = ratio * E[education]
    return np.column_stack([data["wage"] - theta[0] * theta[1], data["education"] - theta[1]])


# The ratio is a parameter of the GMM problem itself; just identified, its
# robust standard error is the delta-method one. (StatsPAI 1.48.0 also stores
# the covariance matrix of an sp.gmm fit, so sp.nlcom on two mean parameters
# would give the same number.)
gm = sp.gmm(ratio_moments, np.array([ratio, me]), data=mwm, method="onestep", se="robust",
            param_names=["ratio", "me"])
ex10_5_gmm = est(["ratio", "me"], gm.params, gm.std_errors)
print(gm.params.values, gm.std_errors.values)

# %% [markdown]
# ## Ex. 10.6 — Standard error of the variance
#
# ```r
# sdwage2 <- sd((wage-mwage)^2); sevwage <- sdwage2/sqrt(n)
# ```

# %%
sd2 = ((wage - mw) ** 2).std(ddof=1)
ex10_6 = scalars(sd_wage2=sd2, se_var=sd2 / np.sqrt(n))
print(ex10_6.params)

# %% [markdown]
# ## Ex. 10.7 — Gamma model
#
# The book's moment estimator $\hat\alpha = \bar w^2/s^2$, $\hat\beta =
# s^2/\bar w$ ($s^2$ with divisor n − 1) and its delta-method standard
# errors, then the exact GMM solution of the two moment conditions
# $E[w] = \alpha\beta$, $E[w^2] = \alpha\beta^2 + (\alpha\beta)^2$ (divisor
# n, hence slightly different estimates).
#
# ```stata
# gmm (wage - {shape}*{scale}) (wage^2 - {shape}*{scale}^2 - ({shape}*{scale})^2), ///
#     onestep winitial(identity) vce(robust) from(shape 1.2 scale 26)
# ```

# %%
vw = wage.var(ddof=1)
alpha, beta = mw ** 2 / vw, vw / mw
H = np.array([[-1 / beta ** 2, 1 / mw], [2 * (1 + alpha) / beta, -(2 + 1 / alpha)]])
Vm = np.array([[np.var(wage ** 2, ddof=1), np.cov(wage, wage ** 2)[0, 1]],
               [np.cov(wage, wage ** 2)[0, 1], vw]])
Vg = H.T @ Vm @ H / n
ex10_7 = est(["shape", "scale"], [alpha, beta], np.sqrt(np.diag(Vg)))
print(ex10_7.params.values, ex10_7.std_errors.values)


def gamma_moments(theta, data):
    a, b = theta
    w = data["wage"].to_numpy()
    return np.column_stack([w - a * b, w ** 2 - a * b ** 2 - (a * b) ** 2])


gg = sp.gmm(gamma_moments, np.array([alpha, beta]), data=mwm, method="onestep", se="robust",
            param_names=["shape", "scale"])
ex10_7_gmm = est(["shape", "scale"], gg.params, gg.std_errors)
print(gg.params.values, gg.std_errors.values)

# %% [markdown]
# ## Ex. 10.8 — Lognormal model, and Ex. 10.9 — Student t model
#
# ```r
# theta <- mean(lwage); v2 <- var(lwage)
# mu4 <- mean((wage-mwage)^4); v4 <- var(wage)^2
# v2t <- mu4*vwage/(2*mu4-3*v4); r <- (4*mu4-6*v4)/(mu4-3*v4)
# ```

# %%
ex10_8 = scalars(theta=lwage.mean(), v2=lwage.var(ddof=1))
mu4 = np.mean((wage - mw) ** 4)
v4 = vw ** 2
ex10_9 = scalars(theta=mw, v2=mu4 * vw / (2 * mu4 - 3 * v4), r=(4 * mu4 - 6 * v4) / (mu4 - 3 * v4))
print(ex10_8.params, ex10_9.params, sep="\n")
