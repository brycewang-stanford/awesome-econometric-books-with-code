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
# # Chapter 23 — Methods for Panel Data
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 23, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case studies *Immunization against measles and saving children* (World
# Bank country panel, 1998–2017) and *Import demand and industrial
# production* (Thailand and three neighbours, monthly). The authors' code:
# [`ch23-immunization-life.do`](original/ch23-immunization-life/ch23-immunization-life.do),
# [`ch23-asia-ip-imports.do`](original/ch23-import-demand-and-production/ch23-asia-ip-imports.do).
# Stata reference: [`stata/ch23.do`](stata/ch23.do).
#
# `xtreg ..., fe` is `sp.panel(..., method="fe")`; `areg ..., absorb(c)
# cluster(c)` is the regression with country dummies (see below); Stata's lag
# and difference operators are
# `bkfit.tslag` (the value k periods earlier in the same unit, missing when
# that period is absent).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bkfit import lc, scalars, stata_order, stats, tslag

# %% [markdown]
# ## Case study 23.1 — Immunization and child survival

# %%
imm = read("worldbank-immunization-panel.dta")
imm = imm[imm.groupby("c")["imm"].transform("count") >= 20]
imm = imm[imm.groupby("c")["gdppc"].transform("count") >= 20].copy()
imm["lnpop"] = np.log(imm["pop"])
L = lambda v, k=1: tslag(imm, v, k, "c", "year")
for v, src in (("d_surv", "surv"), ("d_imm", "imm"), ("d_lngdppc", "lngdppc"), ("d_lnpop", "lnpop")):
    imm[v] = imm[src] - L(src)
DETAIL = ("N", "mean", "sd", "min", "p1", "p5", "p25", "p50", "p75", "p95", "p99", "max")
ex23_1_d_surv = stats(imm["d_surv"], *DETAIL)
ex23_1_d_imm = stats(imm["d_imm"], *DETAIL)
ex23_1_summ = scalars(**{f"{s}_{v}": stats(imm[v], s).params[s] for v in ("surv", "imm", "pop", "lngdppc")
                         for s in ("N", "mean", "sd", "min", "max")})
print(imm["c"].nunique(), "countries,", len(imm), "country-years")

# %% [markdown]
# Fixed-effects regressions, weighted by the country's average population,
# standard errors clustered by country.

# %%
imm["avgpop"] = imm.groupby("c")["pop"].transform("mean")


def fe(rhs, weights="avgpop", cluster="c"):
    r = sp.panel(imm, f"surv ~ {rhs}", entity="c", time="year", method="fe", weights=weights, cluster=cluster)
    return stata_order(r, rhs)


ex23_1_fe1 = fe("imm + C(year)")
ex23_1_fe2 = fe("imm + lngdppc + lnpop + C(year)")
ex23_1_fe3 = fe("imm + lngdppc + lnpop + C(year)", weights=None)
ex23_1_fe5 = fe("imm + lngdppc + lnpop + C(year)", cluster=None)
print(pd.DataFrame({m: [f.params["imm"], f.std_errors["imm"]] for m, f in
                    [("FE", ex23_1_fe1), ("FE + controls", ex23_1_fe2), ("unweighted", ex23_1_fe3),
                     ("no cluster", ex23_1_fe5)]}, index=["imm", "se"]).round(4))

# %% [markdown]
# First differences with lags of the change in immunization, weighted by
# population, clustered by country.

# %%
for k in range(1, 6):
    for v in ("d_imm", "d_lngdppc", "d_lnpop"):
        imm[f"L{k}_{v}"] = L(v, k)
imm["d2_imm"] = imm["d_imm"] - L("d_imm")
for k in range(1, 5):
    imm[f"L{k}_d2_imm"] = L("d2_imm", k)
for k in range(1, 4):
    imm[f"F{k}_d_imm"] = L("d_imm", -k)


def fd(rhs, data=None):
    r = sp.regress(f"d_surv ~ {rhs}", data=imm if data is None else data, weights="pop", cluster="c")
    return stata_order(r, rhs) if "C(" in rhs else r


lags = "d_imm + " + " + ".join(f"L{k}_d_imm" for k in range(1, 6))
cum = "L5_d_imm + d2_imm + " + " + ".join(f"L{k}_d2_imm" for k in range(1, 5))
ctrl = " + ".join(["d_lngdppc"] + [f"L{k}_d_lngdppc" for k in range(1, 6)]
                  + ["d_lnpop"] + [f"L{k}_d_lnpop" for k in range(1, 6)])
ex23_1_fd = fd("d_imm")
ex23_1_fd_lags = fd(lags)
ex23_1_fd_cum = fd(cum)
ex23_1_fd_leads = fd(cum + " + F1_d_imm + F2_d_imm + F3_d_imm")
ex23_1_fd_year = fd(cum + " + C(year)")
r = sp.regress(f"d_surv ~ {cum} + {ctrl} + C(year)", data=imm, weights="pop", cluster="c")
ex23_1_fd_ctrl = stata_order(r, f"{cum} + {ctrl} + C(year)")
# test d_lngdppc + L.d_lngdppc + ... + L5.d_lngdppc = 0 (as lincom)
ex23_1_sum_gdp = lc(sp.lincom(r, " + ".join(["d_lngdppc"] + [f"L{k}_d_lngdppc" for k in range(1, 6)])))
ex23_1_sum_pop = lc(sp.lincom(r, " + ".join(["d_lnpop"] + [f"L{k}_d_lnpop" for k in range(1, 6)])))
ex23_1_fd_year_s = fd(cum + " + C(year)", data=imm[imm["d_lngdppc"].notna()])
# areg ..., absorb(c) cluster(c). areg counts the absorbed country effects in the
# small-sample factor (N - 1) / (N - K); sp.feols(... | c) follows fixest, which
# does not when the effects are nested in the clusters (standard errors 3.7%
# smaller here). sp.feols(..., ssc={"k_fixef": "full"}) is areg's factor, but
# ssc= needs the optional pyfixest engine. areg is the regression with country
# dummies, so that is what is run; the dummies are left out of the comparison,
# as Stata does not report them.
r = sp.regress(f"d_surv ~ {cum} + {ctrl} + C(year) + C(c)", data=imm, weights="pop", cluster="c")
# (areg's _cons is the average country effect, the dummy regression's the first
# country's: the constant is not compared)
keep = [p for p in r.params.index if not p.startswith("C(c)") and p != "Intercept"]
ex23_1_fd_fe = stata_order(type("R", (), {"params": r.params[keep], "std_errors": r.std_errors[keep], "nobs": r.nobs})(),
                           f"{cum} + {ctrl} + C(year)")
print(pd.DataFrame({"coef": ex23_1_fd_cum.params, "se": ex23_1_fd_cum.std_errors}).round(4))

# %% [markdown]
# ## Case study 23.2 — Import demand and industrial production

# %%
asia = read("asia-industry_tidy.dta")
asia = asia[asia["year"] >= 1998]
asia = asia[~((asia["year"] == 1998) & (asia["month"] == 1)) & ~((asia["year"] == 2018) & (asia["month"] > 4))].copy()
for cc, name in (("USA", "usa_ip_sa"), ("CHN", "chn_ip_sa")):
    asia[name] = asia["time"].map(asia[asia["countrycode"] == cc].groupby("time")["ind_prod_const_sa"].max())
asia["ln_ip"] = np.log(asia["ind_prod_const_sa"])
asia["ln_usa_imports"] = np.log(asia["usa_imp_sa"])
asia = asia[asia["ln_ip"].notna() & asia["countrycode"].isin(["MYS", "PHL", "SGP", "THA"])].copy()
asia["cc"] = asia["country"].map({v: i for i, v in enumerate(sorted(asia["country"].unique()), 1)})
asia["t"] = (asia["year"] * 12 + asia["month"]).astype(int)
A = lambda v, k=1: tslag(asia, v, k, "cc", "t")
asia["dln_ip"] = asia["ln_ip"] - A("ln_ip")
asia["dln_usa_imports"] = asia["ln_usa_imports"] - A("ln_usa_imports")
asia["d2_imp"] = asia["dln_usa_imports"] - A("dln_usa_imports")      # D.dln_usa_imports
for k in range(1, 5):
    asia[f"L{k}_imp"] = A("dln_usa_imports", k)
for k in range(1, 4):
    asia[f"L{k}_d2_imp"] = A("d2_imp", k)
for k in (1, 2):
    asia[f"L{k}_dln_ip"] = A("dln_ip", k)
tha = asia[asia["countrycode"] == "THA"].sort_values("t")
ex23_2_tha = scalars(**{f"{s}_{v}": stats(tha[v], s).params[s] for v in ("dln_ip", "dln_usa_imports")
                        for s in ("N", "mean", "sd", "min", "max")})
dl = "dln_usa_imports + L1_imp + L2_imp + L3_imp + L4_imp + L1_dln_ip + L2_dln_ip"
cumr = "L4_imp + d2_imp + L1_d2_imp + L2_d2_imp + L3_d2_imp + L1_dln_ip"
ex23_2_tha_dl = sp.regress(f"dln_ip ~ {dl}", data=tha)
ex23_2_tha_cum = sp.regress(f"dln_ip ~ {cumr}", data=tha)
ex23_2_tha_newey = sp.regress(f"dln_ip ~ {cumr}", data=tha.dropna(subset=["dln_ip"] + cumr.split(" + ")),
                              robust="newey", hac_lags=4)
for c in ("MYS", "PHL", "SGP"):
    globals()[f"ex23_2_{c.lower()}"] = sp.regress(f"dln_ip ~ {cumr}", data=asia[asia["countrycode"] == c])
asia["Malaysia"], asia["Philippines"], asia["Singapore"] = [(asia["cc"] == k).astype(int) for k in (1, 2, 3)]
ex23_2_pooled = sp.regress(f"dln_ip ~ {cumr} + Malaysia + Philippines + Singapore", data=asia)
print(sp.esttab(ex23_2_tha_cum, ex23_2_mys, ex23_2_phl, ex23_2_sgp, ex23_2_pooled))

fig, ax = plt.subplots(figsize=(7, 3.5))
ax.plot(tha["t"] / 12, tha["dln_ip"], lw=0.8, label="Thai industrial production")
ax.plot(tha["t"] / 12, tha["dln_usa_imports"], lw=0.8, label="US imports")
ax.set(xlabel="Date (month)", ylabel="Change in log")
ax.legend()
plt.show()

# %%
PARITY_NOTES = {}
