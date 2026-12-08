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
# # Chapter 8 — Multivariate data: copulas and two counts
#
# Cameron and Trivedi, *Regression Analysis of Count Data* (2nd ed.),
# Chapter 8, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch08.do`](stata/ch08.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Section 8.5 draws two Poisson(10) counts joined by a Clayton and by a
# Gumbel copula (Kendall's τ = 0.5 and 0.75); section 8.9 asks whether
# emergency-room visits (EMR) and hospital stays (HOSP) of the NMES elderly
# are independent, with the orthogonal-polynomial tests of Cameron and
# Trivedi (1993), and fits each count alone.
#
# | Stata | StatsPAI |
# |---|---|
# | `ktau y1 y2` | `sp.ktau(df, "y1", "y2")` |
# | `nbreg y x`; `regress one Q1y1Q1y2, noconstant` (N R²) | `sp.nbreg`; `sp.regress("one ~ -1 + q", ...).r2` |
# | `nl (EMR = exp({xb3: $XLIST CONSTANT})), vce(robust)` | `sp.nls(callable, data, y="EMR", vce="robust")` |
#
# The copula draws (the authors' Mata code, here NumPy with seed 10101) are
# written to the data cache so that Stata computes τ on the same numbers.
#
# Not covered: the nonlinear SUR of Table 8.3 (`nlsur`; StatsPAI has
# `sp.sureg` for linear equations only) and the bivariate negative binomial
# by maximum likelihood (an `ml` program; no StatsPAI counterpart), and the
# scatter plots of Figure 8.1.
#
# Original code for this chapter: [`racd08.do`](original/racd08.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import poisson as pois
from racd_data import read
from racdfit import relabel, simfile, summ

# %% [markdown]
# ## 8.5 Clayton and Gumbel copulas (Figure 8.1)
#
# ```stata
# mata: ... u2 = ((v1:^(-theta)) :* (v2:^(-theta/(theta+1)) :- 1) :+ 1) :^(-1/theta) ...
# ktau y1 y2
# ```
# The Poisson(10) count is the inverse CDF of each uniform, as the
# authors' loop computes it.

# %%
rng = np.random.default_rng(10101)
obs = 1000
theta = 2.0
v1, v2 = rng.uniform(size=obs), rng.uniform(size=obs)
u2 = ((v1 ** -theta) * (v2 ** (-theta / (theta + 1)) - 1) + 1) ** (-1 / theta)
clayton = pd.DataFrame({"y1": pois.ppf(v1, 10), "y2": pois.ppf(u2, 10)})
theta = 4.0
alph = 1 / theta
thet = rng.uniform(size=obs) * 3.1415
ww = -np.log(rng.uniform(size=obs))
z = np.sin((1 - alph) * thet) * np.sin(alph * thet) ** (alph / (1 - alph)) / np.sin(thet) ** (1 / (1 - alph))
xx = (z / ww) ** ((1 - alph) / alph)
w1, w2 = rng.uniform(size=obs), rng.uniform(size=obs)
gumbel = pd.DataFrame({"y1": pois.ppf(np.exp(-((-np.log(w1) / xx) ** (1 / theta))), 10),
                       "y2": pois.ppf(np.exp(-((-np.log(w2) / xx) ** (1 / theta))), 10)})
pd.concat([clayton.add_prefix("c_"), gumbel.add_prefix("g_")], axis=1).to_csv(simfile("sim_ch08"), index=False)
kc = sp.ktau(clayton, "y1", "y2")
kg = sp.ktau(gumbel, "y1", "y2")
sec8_5_clayton_tau_a, sec8_5_clayton_tau_b = kc.estimates["tau_a"], kc.statistic
sec8_5_gumbel_tau_a, sec8_5_gumbel_tau_b = kg.estimates["tau_a"], kg.statistic
print(kc.summary())

# %% [markdown]
# ## 8.9 EMR and HOSP: data and independence tests
#
# ```stata
# correlate EMR HOSP [if EMR > 0 & HOSP > 0]
# nbreg $y1 $XLIST
# generate Q1y1 = $y1 - mu1
# generate Q2y1 = ($y1-mu1)^2 - (1+2*alpha1*mu1)*($y1-mu1) - (1+alpha1*mu1)*mu1
# regress one Q1y1Q1y2, noconstant
# scalar test11 = e(N)*e(r2)
# ```

# %%
nm = read("racd06data1healthcare").astype(float)
XN = ["EXCLHLTH", "POORHLTH", "NUMCHRON", "ADLDIFF", "NOREAST", "MIDWEST", "WEST", "AGE", "BLACK", "MALE",
      "MARRIED", "SCHOOL", "FAMINC", "EMPLOYED", "PRIVINS", "MEDICAID"]
sec8_9_summ = summ(nm, ["EMR", "HOSP"])
sec8_9_corr = float(nm[["EMR", "HOSP"]].corr().iloc[0, 1])
pos = nm[(nm.EMR > 0) & (nm.HOSP > 0)]
sec8_9_corr_pos = float(pos[["EMR", "HOSP"]].corr().iloc[0, 1])
Q = {}
for j, yv in ((1, "EMR"), (2, "HOSP")):
    m = sp.nbreg(f"{yv} ~ " + " + ".join(XN), data=nm)
    mu = np.asarray(m.predict(nm), dtype=float)
    a = m.model_info["dispersion"]
    yy = nm[yv].to_numpy()
    Q[f"Q1y{j}"] = yy - mu
    Q[f"Q2y{j}"] = (yy - mu) ** 2 - (1 + 2 * a * mu) * (yy - mu) - (1 + a * mu) * mu
Q = pd.DataFrame(Q)
Q["one"] = 1.0
for a_, b_ in ((1, 1), (1, 2), (2, 1), (2, 2)):
    Q["q"] = Q[f"Q{a_}y1"] * Q[f"Q{b_}y2"]
    globals()[f"sec8_9_test{a_}{b_}"] = len(Q) * sp.regress("one ~ -1 + q", data=Q).r2
print({t: round(globals()[f"sec8_9_test{t}"], 3) for t in ("11", "12", "21", "22")})

# %% [markdown]
# ## 8.9 Single-equation estimators
#
# ```stata
# nl (EMR = exp({xb3: $XLIST CONSTANT})), vce(robust)
# nl (HOSP = exp({xb4: $XLIST CONSTANT})), vce(robust)
# poisson EMR $XLIST, vce(robust)
# nbreg EMR $XLIST, vce(robust)
# ```

# %%
for yv, tag in (("EMR", "xb3"), ("HOSP", "xb4")):
    fit = sp.nls(lambda c, data: np.exp(sum(c[v] * data[v] for v in XN) + c["CONSTANT"]), nm, y=yv,
                 start={**{v: 0.0 for v in XN}, "CONSTANT": 0.0}, vce="robust")
    globals()[f"sec8_9_nls_{yv}"] = relabel(fit, [f"{tag}_{v}" for v in XN + ["CONSTANT"]], XN + ["CONSTANT"])
    globals()[f"sec8_9_poisson_{yv}"] = sp.poisson(f"{yv} ~ " + " + ".join(XN), data=nm, robust="robust")
    globals()[f"sec8_9_nb2_{yv}"] = sp.nbreg(f"{yv} ~ " + " + ".join(XN), data=nm, robust="robust")
print(sec8_9_nb2_EMR.summary())

# %%
PARITY_NOTES = {
    "sec8_9_nls_EMR": "StatsPAI difference: sp.nls stops just short of the minimum (residual sum of squares "
                      "6e-8 above Stata's 1995.25241641); coefficients differ by up to 2.5e-3 (relative). StatsPAI main matches Stata",
    "sec8_9_nls_HOSP": "StatsPAI difference: sp.nls stops just short of the minimum (residual sum of squares "
                       "2e-8 above Stata's 2239.97694170); coefficients differ by up to 2.3e-4 (relative). StatsPAI main matches Stata",
}
