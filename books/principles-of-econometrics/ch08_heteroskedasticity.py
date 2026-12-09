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
# # Chapter 8 — Heteroskedasticity
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 8,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch08.do`](stata/ch08.do) runs Adkins and Hill's
# `chap08.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Stata's `vce(robust)` is HC1 (`robust="hc1"`); `weights=` in `sp.regress`
# are analytic weights, Stata's `[aweight=]`. `sp.hetregress(het=,
# method="twostep" | "ml")` is Stata's `hetregress`, the two-step and
# maximum-likelihood estimators of the multiplicative heteroskedasticity
# model; the feasible GLS steps the book derives by hand come first.
#
# Original code for this chapter: [`chap08.do`](original/chap08.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from poe_data import mc_het_csv, read_data
from poefit import Fit

food = read_data("food")

# %% [markdown]
# ## Examples 8.1–8.3 — Robust standard errors and GLS for the food data
#
# ```stata
# regress food_exp income
# reg food_exp income, vce(robust)
# reg ystar x1star x2star, noconstant       // var(e) = sigma^2 income
# reg food_exp income [aweight=1/income]
# ```

# %%
ex8_1 = sp.regress("food_exp ~ income", data=food)
ex8_2 = sp.regress("food_exp ~ income", data=food, robust="hc1")
food["ystar"] = food.food_exp / np.sqrt(food.income)
food["x1star"], food["x2star"] = 1 / np.sqrt(food.income), np.sqrt(food.income)
ex8_3_transformed = sp.regress("ystar ~ x1star + x2star - 1", data=food)
food["w_inc"] = 1 / food.income
ex8_3_wls = sp.regress("food_exp ~ income", data=food, weights="w_inc")
ex8_3_wls_robust = sp.regress("food_exp ~ income", data=food, weights="w_inc", robust="hc1")
print(sp.regtable(ex8_1, ex8_2, ex8_3_wls, ex8_3_wls_robust,
                  model_labels=["OLS", "OLS robust", "GLS", "GLS robust"]))

# %% [markdown]
# ## Example 8.4 — Feasible GLS with var(e) = exp(a1 + a2 ln(income))
#
# ```stata
# reg lehat_sq z2          // ln(ehat^2) on ln(income)
# predict sighat, xb
# regress food_exp income [aweight=1/exp(sighat)]
# ```

# %%
food["z2"] = np.log(food.income)
food["lehat_sq"] = np.log(np.asarray(ex8_1.residuals()) ** 2)
ex8_4_variance = sp.regress("lehat_sq ~ z2", data=food)
# predict and gen store floats (4 bytes) in Stata
food["wt"] = np.exp(np.asarray(ex8_4_variance.predict()).astype("float32")).astype("float32").astype(float)
food["w_fgls"] = 1 / food.wt
ex8_4_fgls = sp.regress("food_exp ~ income", data=food, weights="w_fgls")
print(ex8_4_fgls.summary())

# %% [markdown]
# The same model with `hetregress`, two-step and maximum likelihood. Each
# fit has two equations: the mean (`food_exp`) and `lnsigma2`, the log of
# the error variance.
#
# ```stata
# hetregress food_exp income, twostep het(z2)
# hetregress food_exp income, het(z2)
# ```

# %%
def het_eqs(r):
    """The mean and lnsigma2 equations of an sp.hetregress fit, as two results."""
    v = [t for t in r.params.index if t.startswith("lnsigma2:")]
    m = [t for t in r.params.index if t not in v]
    short = {t: t.split(":", 1)[1] for t in v}
    return (Fit(r.params[m], r.std_errors[m], int(r.nobs)),
            Fit(r.params[v].rename(short), r.std_errors[v].rename(short), int(r.nobs)))


h2 = sp.hetregress(formula="food_exp ~ income", data=food, het="z2", method="twostep")
hml = sp.hetregress(formula="food_exp ~ income", data=food, het="z2", method="ml")
print(hml.summary())
ex8_4_het2, ex8_4_het2_lnsig2 = het_eqs(h2)
ex8_4_hetml, ex8_4_hetml_lnsig2 = het_eqs(hml)
ex8_4_hetml_lr = hml.model_info["het_test"]["chi2"]

# %% [markdown]
# ## Example 8.5 — A heteroskedastic partition: metropolitan vs rural wages (Midwest)

# %%
cps = read_data("cps5_small")
mw = cps[cps.midwest == 1].copy()
ex8_5_robust = sp.regress("wage ~ educ + exper + metro", data=mw, robust="hc1")
mw["lehat2"] = np.log(np.asarray(ex8_5_robust.residuals()) ** 2)
ex8_5_variance = sp.regress("lehat2 ~ metro", data=mw)
mw["h"] = np.exp(ex8_5_variance.params["metro"] * mw.metro).astype("float32").astype(float)
mw["w_h"] = 1 / mw.h
ex8_5_fgls = sp.regress("wage ~ educ + exper + metro", data=mw, weights="w_h")
ex8_5_fgls_robust = sp.regress("wage ~ educ + exper + metro", data=mw, weights="w_h", robust="hc1")
print(sp.regtable(ex8_5_robust, ex8_5_fgls, ex8_5_fgls_robust))

# %% [markdown]
# ```stata
# hetregress wage educ exper metro, twostep het(metro)
# hetregress wage educ exper metro, het(metro)
# ```

# %%
h2 = sp.hetregress(formula="wage ~ educ + exper + metro", data=mw, het="metro", method="twostep")
hml = sp.hetregress(formula="wage ~ educ + exper + metro", data=mw, het="metro", method="ml")
print(hml.summary())
ex8_5_het2, ex8_5_het2_lnsig2 = het_eqs(h2)
ex8_5_hetml, ex8_5_hetml_lnsig2 = het_eqs(hml)
ex8_5_hetml_lr = hml.model_info["het_test"]["chi2"]

# %% [markdown]
# ## Examples 8.6–8.7 — Goldfeld–Quandt tests
#
# The ratio of the error variances of the two parts of the sample: metro vs
# rural wages, and the 20 highest vs the 20 lowest incomes.

# %%
def s2(m) -> float:
    return float((np.asarray(m.residuals()) ** 2).sum() / (m.nobs - len(m.params)))


rural = sp.regress("wage ~ educ + exper", data=mw[mw.metro == 0])
metro = sp.regress("wage ~ educ + exper", data=mw[mw.metro == 1])
ex8_6_gq = s2(metro) / s2(rural)
from scipy import stats
ex8_6_f975 = stats.f.ppf(0.975, metro.nobs - 3, rural.nobs - 3)
fs = food.sort_values("income", kind="stable")
ex8_7_gq = s2(sp.regress("food_exp ~ income", data=fs.iloc[20:])) / s2(sp.regress("food_exp ~ income", data=fs.iloc[:20]))
print(f"GQ (metro/rural) = {ex8_6_gq:.4f} against F(0.975) = {ex8_6_f975:.4f}; GQ (food) = {ex8_7_gq:.4f}")

# %% [markdown]
# ## Example 8.8 — Breusch–Pagan and White tests: entertainment spending
#
# ```stata
# reg entert income college advanced
# estat hettest income, iid
# estat imtest, white
# ```

# %%
cex = read_data("cex5_small")
cex = cex[cex.entert > 0].copy()
cex["lentert"] = np.log(cex.entert)
for tag, y in (("", "entert"), ("_log", "lentert")):
    m = sp.regress(f"{y} ~ income + college + advanced", data=cex)
    globals()[f"ex8_8{tag}"] = m
    bp = sp.estat(m, "hettest", variables=["income"], version="iid", print_results=False)
    white = sp.estat(m, "white", print_results=False)
    globals()[f"ex8_8{tag}_bp"], globals()[f"ex8_8{tag}_white"] = bp["statistic"], white["statistic"]
    print(f"{y}: Breusch-Pagan (income) = {bp['statistic']:.4f}, White = {white['statistic']:.4f}")

# %% [markdown]
# ## Example 8.9 — The linear probability model
#
# The variance of a 0/1 outcome is p(1 − p): GLS with that variance, either
# omitting the observations with a negative predicted probability or
# truncating the prediction at 0.01.

# %%
coke = read_data("coke")
fc = "coke ~ pratio + disp_coke + disp_pepsi"
ex8_9_white = sp.estat(sp.regress(fc, data=coke), "white", print_results=False)["statistic"]
ex8_9_robust = sp.regress(fc, data=coke, robust="hc1")
coke["p"] = np.asarray(ex8_9_robust.predict()).astype("float32").astype(float)
coke["w_var"] = 1 / (coke.p * (1 - coke.p)).astype("float32").astype(float)
ex8_9_omit = sp.regress(fc, data=coke[coke.p > 0], weights="w_var")
pcut = np.where(coke.p < 0.01, 0.01, coke.p)
coke["w_cut"] = 1 / (pcut * (1 - pcut)).astype("float32").astype(float)
ex8_9_trunc = sp.regress(fc, data=coke, weights="w_cut")
print(sp.regtable(ex8_9_robust, ex8_9_omit, ex8_9_trunc, model_labels=["Robust", "Omit", "Trunc"]))

# %% [markdown]
# ## Example 8.10 — HC1, HC2 and HC3 standard errors

# %%
ex8_10_robust, ex8_10_hc2, ex8_10_hc3 = (sp.regress("food_exp ~ income", data=food, robust=h)
                                         for h in ("hc1", "hc2", "hc3"))
print(sp.regtable(ex8_10_robust, ex8_10_hc2, ex8_10_hc3, ex8_1, model_labels=["HC1", "HC2", "HC3", "OLS"]))

# %% [markdown]
# ## Appendix 8E — Monte Carlo: OLS, robust standard errors, FGLS and GLS
#
# Designs 1–3 of Table 8E.1 (N = 100): σ = 3 exp(1 + α₂ x₂)/η with α₂ = 0, 0.3,
# 0.5, and y = 5 + x₂ + 0·x₃ + σu. 1,000 replications drawn once
# (`poe_data.mc_het_csv`; the two N = 5,000 designs are left out). Each
# replication: OLS with usual and robust standard errors, the Breusch–Pagan
# NR² statistic, FGLS with h = exp(γ₂x₂ + γ₃x₃) estimated, and GLS with h = x₂.

# %%
def het_one(d: pd.DataFrame) -> dict:
    f = "y ~ x2 + x3"
    ols, rob = sp.regress(f, data=d), sp.regress(f, data=d, robust="hc1")
    d = d.assign(e2=np.asarray(ols.residuals()) ** 2)
    bp = sp.regress("e2 ~ x2 + x3", data=d)
    g = sp.regress("le2 ~ x2 + x3", data=d.assign(le2=np.log(d.e2))).params
    d = d.assign(w0=1 / np.exp(g["x2"] * d.x2 + g["x3"] * d.x3), wg=1 / d.x2)
    fg, fgr = sp.regress(f, data=d, weights="w0"), sp.regress(f, data=d, weights="w0", robust="hc1")
    gl, glr = sp.regress(f, data=d, weights="wg"), sp.regress(f, data=d, weights="wg", robust="hc1")
    return {"b2": ols.params["x2"], "b2se": ols.std_errors["x2"], "b2robse": rob.std_errors["x2"],
            "bprej": float(stats.chi2.sf(bp.nobs * bp.r2, 2) < 0.05),
            "b2f": fg.params["x2"], "b2fse": fg.std_errors["x2"], "b2frse": fgr.std_errors["x2"],
            "b2g": gl.params["x2"], "b2gse": gl.std_errors["x2"], "b2grse": glr.std_errors["x2"]}


rows = []
for d, (het, eta) in enumerate(((0, 2.7182818), (0.3, 6.938608), (0.5, 13.8982)), start=1):
    mc = pd.read_csv(mc_het_csv(d))
    mc["x2"], mc["x3"] = 1 + 4 * mc.a, 1 + 4 * mc.b
    mc["y"] = 5 + mc.x2 + 3 * np.exp(1 + het * mc.x2) / eta * mc.u
    sim = pd.DataFrame([het_one(g) for _, g in mc.groupby("rep")])
    for v in sim:
        globals()[f"ex8e_{d}_{v}"] = Fit(pd.Series({"mean": sim[v].mean()}), pd.Series({"mean": sim[v].std(ddof=1)}))
    rows.append(sim.mean().rename(f"alpha2 = {het}"))
table = pd.DataFrame(rows).T
print(table.round(4))
