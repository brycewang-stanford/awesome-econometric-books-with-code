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
# # Chapter 23 — Nonlinear Panel Models
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 23.3 (`mma23p1pannonlin.do`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata reference
# run [`stata/ch23.do`](stata/ch23.do).
#
# Patents and R&D (Hall, Griliches and Hausman): 346 firms, 1975–1979;
# patents `PAT` on log R&D `LOGR` (Table 23.1).
#
# * pooled Poisson: `sp.poisson`; fixed effects (`xtpoisson, fe`): the
#   Poisson with firm dummies, `sp.poisson` (the same estimates and
#   variance as the conditional likelihood; `sp.fepois` gives the same
#   estimates and is used in the bootstrap);
# * random effects with normal heterogeneity (`xtpoisson, re normal`):
#   `sp.mepoisson`, 12-point adaptive quadrature as Stata;
# * random effects with gamma heterogeneity (`xtpoisson, re`): not in
#   StatsPAI; its closed-form likelihood is maximized by hand
#   (`mma_panel.xtpoisson_re`);
# * population averaged (`xtpoisson, pa`, i.e. `xtgee` with an
#   exchangeable correlation) and NLS (`xtgee, family(gaussian)
#   link(log)`): `sp.gee`.
#
# The panel bootstraps (500 resamples of firms) use the shared draws of
# `mma_sim.py`; a firm drawn twice enters as two panels.
#
# Original code for this chapter:
# [`mma23p1pannonlin.do`](original/mma23p1pannonlin.do)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read
from mma_panel import boot_panel, xtpoisson_re
from mma_sim import boot_counts
from mmafit import Fit, coefs, scalars

warnings.simplefilter("ignore")

names = ("CUSIP ARDSSIC SCISECT LOGK SUMPAT".split() + [f"LOGR{y}" for y in range(70, 80)]
         + [f"PAT{y}" for y in range(70, 80)])
wide = read("patr7079.asc", names=names)
wide["id"] = np.arange(1, len(wide) + 1)
pat = (pd.wide_to_long(wide, ["PAT", "LOGR"], i="id", j="year").reset_index()
       .sort_values(["id", "year"]).reset_index(drop=True))
pat["LPAT"] = np.log(pat.PAT.where(pat.PAT > 0, 0.5))
pat = pat[pat.year >= 75].reset_index(drop=True)
print(pat[["PAT", "LPAT", "LOGR"]].describe().T.round(3))

# %% [markdown]
# ## Linear models of log patents (zeros set to 0.5)

# %%
sec23_3_lin_ols_panel = sp.regress("LPAT ~ LOGR", data=pat, cluster="id")
sec23_3_lin_fe = sp.panel(pat, "LPAT ~ LOGR", entity="id", time="year", method="fe", ssc="stata")
sec23_3_lin_re = sp.panel(pat, "LPAT ~ LOGR", entity="id", time="year", method="re", ssc="stata")

# %% [markdown]
# ## Table 23.1 — Poisson panel estimators

# %%
sec23_3_poisson = sp.poisson("PAT ~ LOGR", data=pat)
sec23_3_poisson_het = sp.poisson("PAT ~ LOGR", data=pat, robust="robust")
sec23_3_poisson_panel = sp.poisson("PAT ~ LOGR", data=pat, cluster="id")
# conditional (fixed effects) Poisson = Poisson with firm dummies, without
# the firms whose patents are all zero (as xtpoisson, fe drops them). The
# dummies give Stata's standard error; sp.fepois(vcov="iid") gives the same
# coefficient but scales its variance by (n - 1)/(n - K) with the 323 fixed
# effects counted in K (fixest's small-sample adjustment, 11.8% here).
pos = pat[pat.groupby("id").PAT.transform("sum") > 0]
fe_d = sp.poisson("PAT ~ LOGR + C(id)", data=pos)
sec23_3_poisson_fe = Fit(fe_d.params[["LOGR"]], fe_d.std_errors[["LOGR"]], len(pos))

me = sp.mepoisson(pat, y="PAT", x_fixed=["LOGR"], group="id", nAGQ=12)
sec23_3_poisson_re_normal = Fit(me.params[["LOGR", "_cons"]], me.bse[["LOGR", "_cons"]], len(pat))
s2u = me.variance_components["var(_cons)"]
# Stata reports ln(sigma_u^2) (/lnsig2u); its s.e. by the delta method
sec23_3_poisson_re_normal_aux = scalars(ln_sig2u=np.log(s2u),
                                        se_ln_sig2u=me.variance_components_se["var(_cons)"] / s2u,
                                        ll=me.log_likelihood)
print(me.summary())


# gamma random effects by hand (mma_panel.xtpoisson_re)
gre = xtpoisson_re(pat, "PAT", ["LOGR"], "id")
sec23_3_poisson_re, sec23_3_poisson_re_aux = gre.fit, gre.aux

sec23_3_poisson_pa = sp.gee("PAT ~ LOGR", pat, id="id", family="poisson", corstr="exchangeable", time="year",
                            vce="model", dof_correction=False, scale=1)
sec23_3_poisson_pa_panel = sp.gee("PAT ~ LOGR", pat, id="id", family="poisson", corstr="exchangeable",
                                  time="year", vce="robust", dof_correction=False)
sec23_3_nls = sp.gee("PAT ~ LOGR", pat, id="id", family="gaussian", link="log", corstr="independence",
                     vce="model", dof_correction=False)
sec23_3_nls_panel = sp.gee("PAT ~ LOGR", pat, id="id", family="gaussian", link="log", corstr="independence",
                           vce="robust", dof_correction=False)
print(pd.DataFrame({k: [globals()[f"sec23_3_{k}"].params["LOGR"], globals()[f"sec23_3_{k}"].std_errors["LOGR"]]
                    for k in ("poisson", "poisson_panel", "poisson_fe", "poisson_re", "poisson_re_normal",
                              "poisson_pa", "poisson_pa_panel", "nls", "nls_panel")},
                   index=["LOGR", "s.e."]).round(4).T)

# %% [markdown]
# ## Panel bootstrap standard errors (500 resamples of firms)

# %%
W = boot_counts("ch23_pat", len(pat), 500, 10003, clusters=pat.id)


BOOT = {
    "poisson": lambda d: coefs(sp.poisson("PAT ~ LOGR", data=d), ["LOGR", "_cons"]),
    "poisson_fe": lambda d: sp.fepois("PAT ~ LOGR | id", d, vcov="iid").params[["LOGR"]].to_numpy(),
    "poisson_re": lambda d: xtpoisson_re(d, "PAT", ["LOGR"], "id", start=gre.theta).theta[:2],
    "poisson_pa": lambda d: sp.gee("PAT ~ LOGR", d, id="id", family="poisson", corstr="exchangeable", time="year",
                                   dof_correction=False).params[["LOGR", "Intercept"]].to_numpy(),
    "nls": lambda d: sp.gee("PAT ~ LOGR", d, id="id", family="gaussian", link="log", corstr="independence",
                            dof_correction=False).params[["LOGR", "Intercept"]].to_numpy(),
}
for k, f in BOOT.items():
    draws = np.array([f(boot_panel(pat, W[c])) for c in W.columns])
    se = draws.std(axis=0, ddof=1)
    globals()[f"sec23_3_bootse_{k}"] = scalars(**dict(zip(["LOGR", "cons"], se)))
print(pd.DataFrame({k: globals()[f"sec23_3_bootse_{k}"].params for k in BOOT}).round(4))

PARITY_NOTES = {
    "sec23_3_poisson_re_normal": "Stata's mepoisson stops 2e-4 short on a flat likelihood: Stata's own "
                                 "likelihood (12-point mean-variance adaptive quadrature) is higher at "
                                 "StatsPAI's estimates (-5554.0151420) than at its own (-5554.0151440)",
    "sec23_3_poisson_re_normal_aux": "same estimates as above; the log likelihood StatsPAI reports "
                                     "(-5554.01604) differs from Stata's by 9e-4 because the two adaptive "
                                     "quadrature rules differ",
    "sec23_3_poisson_pa_panel": "Stata's xtgee, vce(robust) multiplies the sandwich by G/(G-1) "
                                "(sqrt(346/345) = 1.00145); sp.gee(vce='robust') does not",
    "sec23_3_nls_panel": "the same G/(G-1) factor of Stata's xtgee, vce(robust)",
}
