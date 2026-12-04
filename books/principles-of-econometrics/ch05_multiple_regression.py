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
# # Chapter 5 — The Multiple Regression Model
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 5,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch05.do`](stata/ch05.do) runs Adkins and Hill's
# `chap05.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Formulas such as `educ + exper + I(exper**2) + educ:exper` put the single
# terms before the products (patsy's order); the Stata commands list the
# regressors in the same order so that the coefficients line up.
#
# Original code for this chapter: [`chap05.do`](original/chap05.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from poe_data import mc_csv, read_data
from poefit import lc, mg, nl, summ

andy = read_data("andy")

# %% [markdown]
# ## Examples 5.1–5.3 — Big Andy's Burger Barn
#
# ```stata
# regress sales price advert
# margins, at(price = 5.50 advert = 1.2)
# scalar sighat2 = e(rss)/e(df_r)
# ```

# %%
ex5_1 = summ(andy, ["sales", "price", "advert"])
ex5_2 = sp.regress("sales ~ price + advert", data=andy)
print(ex5_2.summary())
ex5_2_pred = mg(sp.margins_at(ex5_2, andy, at={"price": [5.5], "advert": [1.2]}))
ex5_3_sighat2 = float((np.asarray(ex5_2.residuals()) ** 2).sum() / (ex5_2.nobs - 3))
andy["sales_star"], andy["price_star"] = andy.sales * 1000, andy.price * 100
ex5_2_star = sp.regress("sales_star ~ price_star + advert", data=andy)
print(f"sigma-hat^2 = {ex5_3_sighat2:.4f}")

# %% [markdown]
# ## Example 5.4 — The Frisch–Waugh–Lovell theorem
#
# Regressing the part of `sales` not explained by `price` on the part of
# `advert` not explained by `price` gives the coefficient of `advert` in the
# full regression.

# %%
andy["sales_resid"] = np.asarray(sp.regress("sales ~ price", data=andy).residuals())
andy["advert_resid"] = np.asarray(sp.regress("advert ~ price", data=andy).residuals())
ex5_4_fwl = sp.regress("sales_resid ~ advert_resid - 1", data=andy)
print(f"FWL slope {ex5_4_fwl.params['advert_resid']:.6f} = full-model slope {ex5_2.params['advert']:.6f}")

# %% [markdown]
# ## Examples 5.5–5.7 — Covariances, interval estimates, a linear combination

# %%
V = ex5_2.vcov()
ex5_5_var_b1, ex5_5_var_b2, ex5_5_var_b3 = (V.loc[k, k] for k in ("Intercept", "price", "advert"))
ex5_5_cov_b1_b2, ex5_5_cov_b1_b3 = V.loc["Intercept", "price"], V.loc["Intercept", "advert"]
ex5_5_cov_b2_b3 = V.loc["price", "advert"]
tc = stats.t.ppf(0.975, ex5_2.nobs - 3)
for v in ("price", "advert"):
    globals()[f"ex5_6_{v}_lb"] = ex5_2.params[v] - tc * ex5_2.std_errors[v]
    globals()[f"ex5_6_{v}_ub"] = ex5_2.params[v] + tc * ex5_2.std_errors[v]
r = sp.lincom(ex5_2, "-0.4*price + 0.8*advert", alpha=0.10)
ex5_7, (ex5_7_lb, ex5_7_ub) = lc(r), r["ci"]
print(f"change in sales from -40c in price and +$800 in advertising: {r['estimate']:.4f}, "
      f"90% interval [{ex5_7_lb:.4f}, {ex5_7_ub:.4f}]")

# %% [markdown]
# ## Examples 5.8–5.12 — Hypothesis tests

# %%
dfr = ex5_2.nobs - 3
t_price = ex5_2.params["price"] / ex5_2.std_errors["price"]
ex5_8_t, ex5_8_p = t_price, 2 * stats.t.sf(abs(t_price), dfr)
ex5_9_t = ex5_2.params["advert"] / ex5_2.std_errors["advert"]
ex5_10_p = stats.t.cdf(t_price, dfr)
ex5_11_t = (ex5_2.params["advert"] - 1) / ex5_2.std_errors["advert"]
ex5_11_p = stats.t.sf(ex5_11_t, dfr)
r = sp.lincom(ex5_2, "-0.2*price - 0.5*advert")
ex5_12, ex5_12_p = lc(r), stats.t.sf(r["estimate"] / r["se"], dfr)
print(f"Example 5.11: t = {ex5_11_t:.3f}, p = {ex5_11_p:.4f}; Example 5.12: p = {ex5_12_p:.4f}")

# %% [markdown]
# ## Example 5.14 — A quadratic in advertising
#
# ```stata
# regress sales price advert c.advert#c.advert
# margins, dydx(advert) at(advert=(.5 2))
# ```

# %%
ex5_14 = sp.regress("sales ~ price + advert + I(advert**2)", data=andy)
ex5_14_me = mg(pd.concat([sp.margins(ex5_14, andy, variables=["advert"], at={"advert": a})
                          for a in (0.5, 2)]))
print(ex5_14.summary())

# %% [markdown]
# ## Examples 5.15–5.16 — Interactions in the wage equation
#
# ```stata
# regress wage educ exper c.educ#c.exper
# margins, dydx(exper) at(educ=(8 16 20))
# regress lwage educ exper c.exper#c.exper c.educ#c.exper
# margins, dydx(exper) at(educ=(8 16) exper=(0 20))
# margins, dydx(educ) at(educ=(8 16) exper=(0 20))
# ```

# %%
cps = read_data("cps5_small")
ex5_15 = sp.regress("wage ~ educ + exper + educ:exper", data=cps)
ex5_15_me = mg(pd.concat([sp.margins(ex5_15, cps, variables=["exper"], at={"educ": e})
                          for e in (8, 16, 20)]))
cps["lwage"] = np.log(cps.wage)
ex5_16 = sp.regress("lwage ~ educ + exper + I(exper**2) + educ:exper", data=cps)
grid = [(e, x) for e in (8, 16) for x in (0, 20)]
for v in ("exper", "educ"):
    globals()[f"ex5_16_me_{v}"] = mg(pd.concat(
        [sp.margins(ex5_16, cps, variables=[v], at={"educ": e, "exper": x}) for e, x in grid]))
print(pd.DataFrame({"dy/dexper": ex5_16_me_exper.params.values, "dy/deduc": ex5_16_me_educ.params.values},
                   index=pd.MultiIndex.from_tuples(grid, names=["educ", "exper"])).round(5))

# %% [markdown]
# ## Examples 5.17–5.18 — Optimal advertising; when are wages highest?
#
# ```stata
# nlcom (1-_b[advert])/(2*_b[c.advert#c.advert])
# nlcom (-_b[exper]-_b[c.educ#c.exper]*16)/(2*_b[c.exper#c.exper])
# ```

# %%
ex5_17 = nl(sp.nlcom(ex5_14, "(1 - advert)/(2*_b[I(advert ** 2)])"))
ex5_18 = nl(sp.nlcom(ex5_16, "(-exper - _b[educ:exper]*16)/(2*_b[I(exper ** 2)])"))
print(f"optimal advertising: {ex5_17.params.iloc[0]:.4f} (se {ex5_17.std_errors.iloc[0]:.4f}); "
      f"peak experience at 16 years of schooling: {ex5_18.params.iloc[0]:.3f}")

# %% [markdown]
# ## Examples 5.19–5.20 — Nonlinear functions of the parameters (mc20)

# %%
mc20 = read_data("mc20")
ex5_19_reg = sp.regress("y ~ x", data=mc20)
ex5_19 = nl(sp.nlcom(ex5_19_reg, "exp(x/10)"))
ex5_20 = nl(sp.nlcom(ex5_19_reg, "_cons/x"))

# %% [markdown]
# ## Appendix 5C — Monte Carlo with skewed errors
#
# e = 50 (v − 4)/√8 with v ~ chi-square(4): mean 0, variance 50², and
# skewed. 1,000 replications of N = 40, drawn once (`poe_data.mc_csv`).
# Least squares is still unbiased, and the intervals for beta2 and for
# g1 = exp(beta2/10) still cover about 95% of the time.

# %%
mc = pd.read_csv(mc_csv("ch05_chi2", chi2_df=4))
mc["x"] = np.where(mc.i > 20, 20.0, 10.0)
mc["y"] = 100 + 10 * mc.x + 50 * (mc.u - 4) / np.sqrt(8)
rows = []
for _, d in mc.groupby("rep"):
    f = sp.regress("y ~ x", data=d)
    rows.append((f.params["Intercept"], f.params["x"],
                 float((np.asarray(f.residuals()) ** 2).sum() / 38), f.std_errors["x"]))
sim = pd.DataFrame(rows, columns=["b1r", "b2r", "sig2r", "se2r"])
tc975 = stats.t.ppf(0.975, 38)
sim["cover"] = (sim.b2r - tc975 * sim.se2r < 10) & (10 < sim.b2r + tc975 * sim.se2r)
sim["reject"] = (sim.b2r - 10) / sim.se2r > stats.t.ppf(0.95, 38)
sim["close"] = sim.b2r.between(9, 11)
sim["g1hat"] = np.exp(sim.b2r / 10)
sim["seg1"] = sim.se2r * sim.g1hat * 0.1
sim["coverg1"] = (sim.g1hat - tc975 * sim.seg1 <= np.e) & (np.e <= sim.g1hat + tc975 * sim.seg1)
sim["rejectg1"] = ((sim.g1hat - np.e) / sim.seg1).abs() > tc975
sim["g2hat"] = sim.b1r / sim.b2r
for v in ["b1r", "b2r", "sig2r", "cover", "reject", "close", "g1hat", "seg1", "coverg1", "rejectg1", "g2hat"]:
    globals()[f"ex5c_1_{v}"] = float(sim[v].astype(float).mean())
print(sim.astype(float).mean().round(4))

# %% [markdown]
# ## Appendix 5D — Bootstrapping g1 = exp(beta2/10) and g2 = beta1/beta2
#
# ```stata
# bootstrap g1boot=exp(_b[x]/10) g2boot=_b[_cons]/_b[x], reps(1999) seed(12345): reg y x
# ```
# The bootstrap resamples differently in Stata and NumPy, so these numbers
# are not compared; the delta-method standard errors above are.

# %%
def g1(d):
    return float(np.exp(sp.regress("y ~ x", data=d).params["x"] / 10))


boot = sp.bootstrap(mc20, g1, n_boot=1999, seed=12345)
print(boot)
