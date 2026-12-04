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
# # Chapter 21 — Linear Panel Models: Basics
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Chapter 21 (`mma21p1panfeandre.do`, `mma21p2panmanual.do`,
# `mma21p3panresiduals.do`, `mma21p4pangls.do`; `mma21p1panbasic.do` is an
# earlier copy of the first), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata reference
# run [`stata/ch21.do`](stata/ch21.do).
#
# Ziliak's (1997) PSID sample: 532 men observed 1979–1988, annual hours
# (`lnhr`) on the hourly wage (`lnwg`), both in logs. The book's panel
# bootstraps (500 resamples of whole individuals, 200 for the between
# regression by hand) use the shared draws of `mma_sim.py`. A resampled
# individual drawn twice enters as two panels (Stata's `idcluster()`), the
# rule of the reference run; Stata 8's `bootstrap, cluster(id)`, which the
# book used, kept one panel identifier for both copies.
#
# Original code for this chapter:
# [`mma21p1panbasic.do`](original/mma21p1panbasic.do),
# [`mma21p1panfeandre.do`](original/mma21p1panfeandre.do),
# [`mma21p2panmanual.do`](original/mma21p2panmanual.do),
# [`mma21p3panresiduals.do`](original/mma21p3panresiduals.do) and
# [`mma21p4pangls.do`](original/mma21p4pangls.do)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read
from mma_panel import boot_panel
from mma_sim import boot_counts
from mmafit import Fit, coefs, scalars

warnings.simplefilter("ignore")

mom = read("MOM.dat", names="lnhr lnwg kids ageh agesq disab id year".split())
print(mom.describe().T.round(3))
NREPS = 500
W = boot_counts("ch21_mom", len(mom), NREPS, 10001, clusters=mom.id)


def boot_se(stat, data, weights=W):
    """Bootstrap standard errors of the statistics ``stat(sample)`` returns."""
    draws = np.array([stat(boot_panel(data, weights[c])) for c in weights.columns])
    return draws.std(axis=0, ddof=1)


def first_difference(data):
    d = data.sort_values(["id", "year"]).copy()
    for v in ("lnhr", "lnwg"):
        d[f"d{v}"] = d.groupby("id")[v].diff()
    return d[d.year > 1979].reset_index(drop=True)


# %% [markdown]
# ## 21.3 Table 21.1 — pooled OLS, between, within, first differences, random effects
#
# `sp.panel(method=...)` for the between (`be`), within (`fe`), random
# effects GLS (`re`) and ML (`mle`) estimators; the first-difference model
# keeps the book's intercept (`regress dlnhr dlnwg`), so it is
# `sp.regress` on the differences. `ssc="stata"` gives `xtreg`'s
# small-sample scaling. The population-averaged estimator (`xtreg, pa`) is
# `sp.gee` with an exchangeable working correlation.

# %%
P = dict(entity="id", time="year")
sec21_3_pols = sp.regress("lnhr ~ lnwg", data=mom)
sec21_3_pols_het = sp.regress("lnhr ~ lnwg", data=mom, robust="hc1")
sec21_3_pols_panel = sp.regress("lnhr ~ lnwg", data=mom, cluster="id")
be = sp.panel(mom, "lnhr ~ lnwg", method="be", ssc="stata", **P)
# (be.nobs is the number of individuals, 532; Stata's e(N) counts the 5320
# observations and e(N_g) the individuals)
sec21_3_be = Fit(be.params, be.std_errors, len(mom))
sec21_3_fe = sp.panel(mom, "lnhr ~ lnwg", method="fe", ssc="stata", **P)
fd = first_difference(mom)
sec21_3_fd = sp.regress("dlnhr ~ dlnwg", data=fd)
sec21_3_fd_het = sp.regress("dlnhr ~ dlnwg", data=fd, robust="hc1")
sec21_3_fd_panel = sp.regress("dlnhr ~ dlnwg", data=fd, cluster="id")
sec21_3_re = sp.panel(mom, "lnhr ~ lnwg", method="re", ssc="stata", **P)
sec21_3_remle = sp.panel(mom, "lnhr ~ lnwg", method="mle", **P)
sec21_3_pa = sp.gee("lnhr ~ lnwg", mom, id="id", corstr="exchangeable", time="year", vce="model",
                    dof_correction=False)
sec21_3_re_sigmas = scalars(sigma_u=sec21_3_re.model_info["sigma_u"], sigma_e=sec21_3_re.model_info["sigma_e"],
                            theta=sec21_3_re.model_info["theta"])
sec21_3_remle_sigmas = scalars(sigma_u=sec21_3_remle.model_info["sigma_u"],
                               sigma_e=sec21_3_remle.model_info["sigma_e"], ll=sec21_3_remle.model_info["ll"])
sec21_3_hausman = sp.hausman(sec21_3_fe, sec21_3_re)["statistic"]
print(pd.DataFrame({k: [globals()[f"sec21_3_{k}"].params["lnwg"], globals()[f"sec21_3_{k}"].std_errors["lnwg"]]
                    for k in ["pols", "pols_panel", "be", "fe", "re", "remle", "pa"]}
                   | {"fd": [sec21_3_fd.params["dlnwg"], sec21_3_fd.std_errors["dlnwg"]]},
                   index=["lnwg", "s.e."]).round(4))
print("Hausman (FE vs RE):", round(sec21_3_hausman, 3))

# %% [markdown]
# ### Panel bootstrap standard errors (500 resamples of individuals)

# %%
def fe_with_cons(d):
    b = sp.panel(d, "lnhr ~ lnwg", method="fe", **P).params["lnwg"]
    return b, d.lnhr.mean() - b * d.lnwg.mean()


BOOT = {
    "pols": lambda d: sp.regress("lnhr ~ lnwg", data=d).params[["lnwg", "Intercept"]].to_numpy(),
    "be": lambda d: coefs(sp.panel(d, "lnhr ~ lnwg", method="be", **P), ["lnwg", "_cons"]),
    "fe": fe_with_cons,
    "re": lambda d: coefs(sp.panel(d, "lnhr ~ lnwg", method="re", **P), ["lnwg", "_cons"]),
    "remle": lambda d: coefs(sp.panel(d, "lnhr ~ lnwg", method="mle", **P), ["lnwg", "_cons"]),
}
for k, f in BOOT.items():
    se = boot_se(f, mom)
    globals()[f"sec21_3_bootse_{k}"] = scalars(lnwg=se[0], cons=se[1])
Wfd = W.loc[(mom.sort_values(["id", "year"]).year > 1979).to_numpy()].reset_index(drop=True)
se = boot_se(lambda d: sp.regress("dlnhr ~ dlnwg", data=d).params[["dlnwg", "Intercept"]].to_numpy(), fd, Wfd)
sec21_3_bootse_fd = scalars(lnwg=se[0], cons=se[1])
print(pd.DataFrame({k: globals()[f"sec21_3_bootse_{k}"].params for k in list(BOOT) + ["fd"]}).round(4))

# %% [markdown]
# ## 21.3 — the same estimators by OLS on transformed data (`mma21p2panmanual.do`)
#
# Between: OLS on individual means. Within: OLS on deviations from means.
# Random effects: OLS on $y_{it} - \hat\lambda \bar y_i$ and
# $x_{it} - \hat\lambda \bar x_i$ (the intercept is not transformed, as in
# the book), $\hat\lambda = 1 - \sqrt{\sigma_e^2/(T\sigma_u^2 + \sigma_e^2)}$
# from the GLS and the ML variance estimates. OLS on the transformed data
# allows panel-robust standard errors (Stata 8's `xtreg` did not), and a
# robust Hausman test: the Wald test of the coefficient of the demeaned
# $x$ added to the random-effects regression.

# %%
T = mom.groupby("id").size().mean()
lam = {}
for k, res in [("regls", sec21_3_re), ("remle", sec21_3_remle)]:
    su, se_ = res.model_info["sigma_u"], res.model_info["sigma_e"]
    lam[k] = 1 - np.sqrt(se_ ** 2 / (T * su ** 2 + se_ ** 2))
sec21_3_lambda = scalars(**lam)
print("lambda: GLS", round(lam["regls"], 4), " ML", round(lam["remle"], 4))

m2 = mom.copy()
for v in ("lnhr", "lnwg"):
    avg = m2.groupby("id")[v].transform("mean")
    m2[f"ave{v}"] = avg
    m2[f"md{v}"] = m2[v] - avg
    for k in ("regls", "remle"):
        m2[f"{k}d{v}"] = m2[v] - lam[k] * avg
wide = m2.groupby("id")[["avelnhr", "avelnwg"]].first().reset_index()
sec21_3_be_ols = sp.regress("avelnhr ~ avelnwg", data=wide)
sec21_3_be_ols_het = sp.regress("avelnhr ~ avelnwg", data=wide, robust="hc1")
Wbe = boot_counts("ch21_be", len(wide), 200, 10002)
se = np.array([sp.regress("avelnhr ~ avelnwg", data=wide.loc[wide.index.repeat(Wbe[c])])
               .params[["avelnwg", "Intercept"]].to_numpy() for c in Wbe.columns]).std(axis=0, ddof=1)
sec21_3_bootse_be_ols = scalars(lnwg=se[0], cons=se[1])
for k, y, x in [("fe", "mdlnhr", "mdlnwg"), ("regls", "reglsdlnhr", "reglsdlnwg"),
                ("remle", "remledlnhr", "remledlnwg")]:
    globals()[f"sec21_3_{k}_ols"] = sp.regress(f"{y} ~ {x}", data=m2)
    globals()[f"sec21_3_{k}_ols_panel"] = sp.regress(f"{y} ~ {x}", data=m2, cluster="id")
    globals()[f"sec21_3_{k}_ols_het"] = sp.regress(f"{y} ~ {x}", data=m2, robust="hc1")
    se = boot_se(lambda d, y=y, x=x: sp.regress(f"{y} ~ {x}", data=d).params[[x, "Intercept"]].to_numpy(), m2)
    globals()[f"sec21_3_bootse_{k}_ols"] = scalars(lnwg=se[0], cons=se[1])

h = sp.regress("reglsdlnhr ~ reglsdlnwg + mdlnwg", data=m2)
hr = sp.regress("reglsdlnhr ~ reglsdlnwg + mdlnwg", data=m2, cluster="id")
sec21_3_hausman_aux = scalars(nonrobust=(h.params["mdlnwg"] / h.std_errors["mdlnwg"]) ** 2,
                              robust=(hr.params["mdlnwg"] / hr.std_errors["mdlnwg"]) ** 2)
print(sec21_3_hausman_aux.params.round(3))

# %% [markdown]
# ## 21.5 Tables 21.2–21.3 — correlations over time of the data and residuals
#
# The correlation of each variable (and residual) between every pair of
# years. Residuals: pooled OLS, within ($e_{it} = (y_{it} - \bar y_i) -
# \hat\beta(x_{it} - \bar x_i)$, Stata's `predict, e` after `xtreg, fe`),
# random effects ($y_{it} - \hat\alpha - \hat\beta x_{it} - \hat u_i$ with
# the BLUP $\hat u_i$) and first differences.

# %%
yrs = list(range(1979, 1989))
r3 = mom.copy()
r3["upols"] = sec21_3_pols.residuals()
b_fe = sec21_3_fe.params["lnwg"]
r3["ufe"] = (r3.lnhr - r3.groupby("id").lnhr.transform("mean")) - b_fe * (r3.lnwg - r3.groupby("id").lnwg.transform("mean"))
b_re, a_re = coefs(sec21_3_re, ["lnwg", "_cons"])
su, se_ = sec21_3_re.model_info["sigma_u"], sec21_3_re.model_info["sigma_e"]
resid_re = r3.lnhr - a_re - b_re * r3.lnwg
u_hat = su ** 2 / (su ** 2 + se_ ** 2 / T) * resid_re.groupby(r3.id).transform("mean")
r3["ure"] = resid_re - u_hat


def year_corr(data, var, years):
    c = data.pivot(index="id", columns="year", values=var)[years].corr()
    return scalars(**{f"c{years[j]}_{years[i]}": c.iloc[i, j]
                      for j in range(len(years)) for i in range(j + 1, len(years))})


for v in ("lnhr", "lnwg", "upols", "ure", "ufe"):
    globals()[f"sec21_5_corr_{v}"] = year_corr(r3, v, yrs)
fd["ufdiff"] = sec21_3_fd.residuals()
for v in ("dlnhr", "dlnwg", "ufdiff"):
    globals()[f"sec21_5_corr_{v}"] = year_corr(fd, v, yrs[1:])
print("first-order correlations:",
      {v: round(globals()[f"sec21_5_corr_{v}"].params.iloc[0], 3) for v in ("lnhr", "upols", "ufe", "ure", "ufdiff")})

# the time-series correlation of hours with its lag for individuals 1 and 2
sec21_5_tscorr = scalars(**{f"id{i}": mom[mom.id == i].sort_values("year").lnhr.autocorr(1) for i in (1, 2)})

# %% [markdown]
# ## 21.5.2 Table 21.4 — pooled GLS: GEE with independent, exchangeable, AR(1) and unstructured errors
#
# `xtgee` divides the scale and correlation moments by $N$
# (`dof_correction=False`); default (model-based) and robust standard
# errors, and the panel bootstrap for the first three.

# %%
GEE = {"ind": "independence", "exch": "exchangeable", "ar1": "ar1", "unstr": "unstructured"}
for k, c in GEE.items():
    for vce, suf in (("model", ""), ("robust", "_robust")):
        try:
            globals()[f"sec21_5_gee_{k}{suf}"] = sp.gee("lnhr ~ lnwg", mom, id="id", corstr=c, time="year",
                                                        vce=vce, dof_correction=False)
        except Exception as err:   # see the note below
            print(f"sp.gee(corstr={c!r}):", type(err).__name__, str(err).splitlines()[0])
for k in ("ind", "exch", "ar1"):
    se = boot_se(lambda d, c=GEE[k]: sp.gee("lnhr ~ lnwg", d, id="id", corstr=c, time="year", vce="model",
                                            dof_correction=False).params[["lnwg", "Intercept"]].to_numpy(), mom)
    globals()[f"sec21_5_bootse_gee_{k}"] = scalars(lnwg=se[0], cons=se[1])
print(pd.DataFrame({k: [globals()[f"sec21_5_gee_{k}"].params["lnwg"], globals()[f"sec21_5_gee_{k}"].std_errors["lnwg"],
                        globals()[f"sec21_5_gee_{k}_robust"].std_errors["lnwg"]]
                    for k in ("ind", "exch", "ar1")}, index=["lnwg", "s.e.", "robust s.e."]).round(4))

PARITY_NOTES = {
    f"sec21_5_gee_{k}_robust": "Stata's xtgee, vce(robust) multiplies the sandwich by G/(G-1) "
                               "(sqrt(532/531) = 1.00094); sp.gee(vce='robust') does not"
    for k in ("ind", "exch", "ar1")
}
