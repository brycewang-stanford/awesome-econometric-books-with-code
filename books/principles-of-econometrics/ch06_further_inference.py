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
# # Chapter 6 — Further Inference in the Multiple Regression Model
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 6,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch06.do`](stata/ch06.do) runs Adkins and Hill's
# `chap06.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# StatsPAI has no `cnsreg`. Restricted least squares is done the way the
# book derives it: substitute the restriction into the model and run OLS on
# the transformed variables. The estimates and standard errors are exactly
# those of `cnsreg`; the coefficient eliminated by the restriction comes back
# with `sp.lincom`.

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from poe_data import read_data
from poefit import Fit, lc, nl, summ


def rss(m) -> float:
    return float((np.asarray(m.residuals()) ** 2).sum())


def criteria(m) -> tuple:
    """AIC and SC of the modelsel program: ln(SSE/N) + 2K/N and ln(SSE/N) + K ln(N)/N."""
    n, k = m.nobs, len(m.params)
    return np.log(rss(m) / n) + 2 * k / n, np.log(rss(m) / n) + k * np.log(n) / n


andy = read_data("andy")

# %% [markdown]
# ## Examples 6.1–6.4 — F tests in Big Andy's model
#
# ```stata
# regress sales price advert c.advert#c.advert
# test (advert)(c.advert#c.advert)
# test price
# ```

# %%
ex6_1_u = sp.regress("sales ~ price + advert + I(advert**2)", data=andy)
ex6_1_r = sp.regress("sales ~ price", data=andy)
dfu = ex6_1_u.nobs - 4
ex6_1_f = ((rss(ex6_1_r) - rss(ex6_1_u)) / 2) / (rss(ex6_1_u) / dfu)
ex6_1_p = stats.f.sf(ex6_1_f, 2, dfu)
ex6_2_f = sp.test(ex6_1_u, "advert I(advert ** 2)")["statistic"]
ex6_3_f = sp.test(ex6_1_u, "price advert I(advert ** 2)")["statistic"]
ex6_4_f = sp.test(ex6_1_u, "price")["statistic"]
print(f"F (from the two SSEs) = {ex6_1_f:.4f}, p = {ex6_1_p:.4f}; with sp.test: {ex6_2_f:.4f}")

# %% [markdown]
# ## Examples 6.5–6.8 — Is $1,900 of advertising optimal?
#
# ```stata
# test _b[advert] + 3.8*_b[c.advert#c.advert] = 1
# test (... = 1) (_b[_cons] + 6*_b[price] + 1.9*_b[advert] + 3.61*_b[c.advert#c.advert] = 80)
# testnl (1-_b[advert])/(2*_b[c.advert#c.advert]) = 1.9
# ```
# `testnl` for a single restriction is the square of the `nlcom` z ratio.

# %%
a2 = "I(advert ** 2)"
ex6_5_f = sp.test(ex6_1_u, f"advert + 3.8*{a2} = 1")["statistic"]
r = sp.lincom(ex6_1_u, f"advert + 3.8*_b[{a2}] - 1")
ex6_5, ex6_6_p = lc(r), stats.t.sf(r["estimate"] / r["se"], dfu)
ex6_7_f = sp.test(ex6_1_u, [f"advert + 3.8*{a2} = 1",
                            f"_cons + 6*price + 1.9*advert + 3.61*{a2} = 80"])["statistic"]
r = sp.nlcom(ex6_1_u, f"(1 - advert)/(2*_b[{a2}]) - 1.9")
ex6_8, ex6_8_f = nl(r), (r["estimate"] / r["se"]) ** 2
print(f"F(advert optimal at 1.9) = {ex6_5_f:.4f}; joint F = {ex6_7_f:.4f}; testnl F = {ex6_8_f:.4f}")

# %% [markdown]
# ## Example 6.9 — Restricted least squares: no money illusion in beer demand
#
# ```stata
# constraint 1 lpb + lpl + lpr + li = 0
# cnsreg lq lpb lpl lpr li, c(1)
# ```
# With the restriction beta_i = −(beta_pb + beta_pl + beta_pr) the model
# becomes ln q on ln(pb/i), ln(pl/i) and ln(pr/i).

# %%
beer = read_data("beer")
for v in ("q", "pb", "pl", "pr", "i"):
    beer[f"l{v}"] = np.log(beer[v])
for v in ("pb", "pl", "pr"):
    beer[f"r{v}"] = beer[f"l{v}"] - beer.li
rls = sp.regress("lq ~ rpb + rpl + rpr", data=beer)
li = sp.lincom(rls, "-rpb - rpl - rpr")
names = ["lpb", "lpl", "lpr", "li", "Intercept"]
ex6_9 = Fit(pd.Series([rls.params["rpb"], rls.params["rpl"], rls.params["rpr"], li["estimate"],
                       rls.params["Intercept"]], index=names),
            pd.Series([rls.std_errors["rpb"], rls.std_errors["rpl"], rls.std_errors["rpr"], li["se"],
                       rls.std_errors["Intercept"]], index=names), nobs=int(rls.nobs))
print(pd.DataFrame({"b": ex6_9.params, "se": ex6_9.std_errors}).round(4))

# %% [markdown]
# ## Examples 6.10–6.12 — Omitted and irrelevant variables; model selection
#
# ```stata
# regress lfaminc hedu wedu
# regress lfaminc hedu
# regress lfaminc hedu wedu kl6
# regress lfaminc hedu wedu kl6 xtra_x5 xtra_x6
# modelsel lfaminc ...        // R2, adjusted R2, AIC, SC
# ```

# %%
edu = read_data("edu_inc")
edu["lfaminc"] = np.log(edu.faminc)
ex6_10_full = sp.regress("lfaminc ~ hedu + wedu", data=edu)
ex6_10_omit = sp.regress("lfaminc ~ hedu", data=edu)
ex6_10_corr = float(edu.hedu.corr(edu.wedu))
ex6_11 = sp.regress("lfaminc ~ hedu + wedu + kl6", data=edu)
ex6_12 = sp.regress("lfaminc ~ hedu + wedu + kl6 + xtra_x5 + xtra_x6", data=edu)
print(sp.regtable(ex6_10_omit, ex6_10_full, ex6_11, ex6_12))
rows = []
for s, spec in enumerate(["hedu", "hedu + wedu", "hedu + wedu + kl6",
                          "hedu + wedu + kl6 + xtra_x5 + xtra_x6"], start=1):
    m = sp.regress(f"lfaminc ~ {spec}", data=edu)
    aic, sc = criteria(m)
    for k, v in (("r2", m.r2), ("r2a", m.r2_adj), ("aic", aic), ("sc", sc)):
        globals()[f"ex6_12_sel{s}_{k}"] = v
    rows.append({"model": spec, "R2": m.r2, "adj R2": m.r2_adj, "AIC": aic, "SC": sc})
print(pd.DataFrame(rows).round(4).to_string(index=False))

# %% [markdown]
# ## Example 6.14 — RESET
#
# ```stata
# regress lfaminc hedu wedu kl6 yhat2              // test yhat2
# regress lfaminc hedu wedu kl6 yhat2 yhat3        // test yhat2 yhat3
# regress faminc hedu wedu kl6
# estat ovtest
# ```
# `predict yhat, xb` stores a float (Stata's default type), so the powers of
# the fitted values carry float rounding; the Python code rounds the same way.
# Stata's `estat ovtest` adds the 2nd to 4th powers of the fitted values:
# `sp.estat(..., "ovtest", powers=4)`.

# %%
# Stata's `predict yhat, xb` stores a float (4 bytes); its powers inherit the rounding
edu["yhat"] = np.asarray(ex6_11.predict()).astype("float32").astype(float)
edu["yhat2"] = (edu.yhat ** 2).astype("float32").astype(float)   # gen yhat2 = yhat^2 is a float too
edu["yhat3"] = (edu.yhat ** 3).astype("float32").astype(float)
ex6_14_f1 = sp.test(sp.regress("lfaminc ~ hedu + wedu + kl6 + yhat2", data=edu), "yhat2")["statistic"]
ex6_14_f2 = sp.test(sp.regress("lfaminc ~ hedu + wedu + kl6 + yhat2 + yhat3", data=edu),
                    "yhat2 yhat3")["statistic"]
ov = sp.estat(sp.regress("faminc ~ hedu + wedu + kl6", data=edu), "ovtest", powers=4, print_results=False)
ex6_14_ovtest = ov["statistic"]
print(f"RESET F: {ex6_14_f1:.4f} (one term), {ex6_14_f2:.4f} (two terms); estat ovtest F = {ex6_14_ovtest:.4f}")

# %% [markdown]
# ## Example 6.13 — Collinearity: adding test scores to a wage equation

# %%
kt = read_data("koop_tobias_87")
kt["lwage"] = np.log(kt.wage)
ex6_13_a = sp.regress("lwage ~ educ + exper + I(exper**2)", data=kt)
ex6_13_b = sp.regress("lwage ~ educ + exper + I(exper**2) + score", data=kt)
print(sp.regtable(ex6_13_a, ex6_13_b))

# %% [markdown]
# ## Example 6.15 — Predicting sales at price $6 and advertising $1,900

# %%
r = sp.lincom(ex6_1_u, f"_cons + 6*price + 1.9*advert + 3.61*_b[{a2}]")
ex6_15 = lc(r)
ex6_15_sef = float(np.sqrt(r["se"] ** 2 + rss(ex6_1_u) / dfu))
print(f"prediction {r['estimate']:.4f}, standard error of the forecast {ex6_15_sef:.4f}")

# %% [markdown]
# ## Example 6.16 — Choosing a house price model: AIC, SC and out-of-sample RMSE
#
# Each model is fitted to the first 800 houses and its RMSE computed on the
# next 100 (the authors' `rmse` program); AIC and SC use all 900.

# %%
br5 = read_data("br5")
br5["lprice"] = np.log(br5.price)
specs = ["sqft + age", "sqft + age + I(age**2)", "sqft + I(sqft**2) + age", "sqft + age + age:sqft",
         "sqft + age + I(age**2) + I(sqft**2)", "sqft + age + I(age**2) + age:sqft",
         "sqft + I(sqft**2) + age + age:sqft", "age + I(age**2) + sqft + I(sqft**2) + age:sqft"]
rows = []
for s, spec in enumerate(specs, start=1):
    m = sp.regress(f"lprice ~ {spec}", data=br5)
    aic, sc = criteria(m)
    train = sp.regress(f"lprice ~ {spec}", data=br5.iloc[:800])
    test = br5.iloc[800:900]
    rmse = float(np.sqrt(np.mean((test.lprice - train.predict(test)) ** 2)))
    globals()[f"ex6_16_m{s}_aic"], globals()[f"ex6_16_m{s}_sc"] = aic, sc
    globals()[f"ex6_16_m{s}_rmse"] = rmse
    rows.append({"model": spec, "AIC": aic, "SC": sc, "out-of-sample RMSE": rmse})
print(pd.DataFrame(rows).round(5).to_string(index=False))

# %% [markdown]
# ## Example 6.17 — Collinearity in the rice production function
#
# ```stata
# reg lprod larea llabor lfert if year==1994
# estat vif
# cnsreg lprod larea llabor lfert if year==1994, c(1)    // constant returns
# reg lprod larea llabor lfert                           // both years
# ```

# %%
rice = read_data("rice5")
for v in ("area", "fert", "labor", "prod"):
    rice[f"l{v}"] = np.log(rice[v])
r94 = rice[rice.year == 1994].copy()
ex6_17_1994 = sp.regress("lprod ~ larea + llabor + lfert", data=r94)
ex6_17_all = sp.regress("lprod ~ larea + llabor + lfert", data=rice)
for tag, m in (("1994", ex6_17_1994), ("all", ex6_17_all)):
    vif = sp.estat(m, "vif", print_results=False)["vif_table"].set_index("variable")["VIF"]
    for v in ("larea", "llabor", "lfert"):
        globals()[f"ex6_17_{tag}_vif_{v}"] = float(vif[v])
    print(tag, "VIF:", {v: round(float(vif[v]), 3) for v in ("larea", "llabor", "lfert")})
# constant returns to scale: lfert = 1 - larea - llabor
r94["y_c"] = r94.lprod - r94.lfert
r94["a_c"], r94["l_c"] = r94.larea - r94.lfert, r94.llabor - r94.lfert
crs = sp.regress("y_c ~ a_c + l_c", data=r94)
fert = sp.lincom(crs, "1 - a_c - l_c")
names = ["larea", "llabor", "lfert", "Intercept"]
ex6_17_cns = Fit(pd.Series([crs.params["a_c"], crs.params["l_c"], fert["estimate"], crs.params["Intercept"]],
                           index=names),
                 pd.Series([crs.std_errors["a_c"], crs.std_errors["l_c"], fert["se"],
                            crs.std_errors["Intercept"]], index=names), nobs=int(crs.nobs))

# %% [markdown]
# ## Example 6.18 — Influential observations in the house price equation

# %%
ex6_18 = sp.regress("lprice ~ sqft + age + I(age**2)", data=br5)
im = sp.influence_measures(ex6_18)
infl = pd.DataFrame({"dfb_sqft": im.dfbeta_sqft, "dfb_age": im.dfbeta_age,
                     "dfb_age2": im["dfbeta_I(age ** 2)"], "student_res": im.rstudent,
                     "lever": im.leverage, "dffits": im.dfits})
ex6_18_infl = summ(infl, list(infl))
print("largest |DFFITS|:", infl.dffits.abs().nlargest(5).round(4).to_dict())

# %% [markdown]
# ## Examples 6.19–6.20 — Nonlinear least squares
#
# ```stata
# nl (y = {b}*x1 + {b}^2*x2), variables(x1 x2)
# nl (eaf = {alpha}/(1 + exp(-{beta}-{delta}*t))), variables(eaf t)
# nlcom -_b[beta:_cons]/_b[delta:_cons]
# ```

# %%
ex6_19 = sp.nls("y ~ {b}*x1 + {b}^2*x2", data=read_data("nlls"))
steel = read_data("steel")
steel_nl = sp.nls("eaf ~ {alpha}/(1 + exp(-{beta} - {delta}*t))", data=steel,
                  start={"alpha": 0.8, "beta": -1, "delta": 0.1})
ex6_20 = nl(sp.nlcom(steel_nl, "-beta/delta"))
print(steel_nl.summary())
# (compare.py sets aside a parameter called "alpha" as an auxiliary one, so the
# three parameters are compared under other names)
ex6_20_nl = Fit(steel_nl.params.rename(lambda k: f"{k}_"), steel_nl.std_errors.rename(lambda k: f"{k}_"),
                nobs=int(steel_nl.nobs))
print(f"year of the inflection point (t): {ex6_20.params.iloc[0]:.3f}")

PARITY_NOTES = {
    "ex6_14_f2": "ill-conditioned: yhat is about 11, so yhat^2 and yhat^3 are nearly collinear with "
                 "yhat and the constant, and the F statistic moves in the third decimal with the "
                 "rounding of yhat (1.2783 to 1.2870 for double or float storage); estat ovtest, "
                 "which rescales the fitted values, agrees exactly (ex6_14_ovtest)",
}
