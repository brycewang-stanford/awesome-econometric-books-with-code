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
# # Chapter 2 — The Simple Linear Regression Model
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 2,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# Stata code is Adkins and Hill's *Using Stata for Principles of Econometrics*
# (`chap02.do`); the do-file [`stata/ch02.do`](stata/ch02.do) runs it, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Elasticities (`margins, eyex()`) come from `sp.slopes` and `sp.avg_slopes`
# with `slope="eyex"`. `sp.margins` has no `expression()`, so marginal effects
# of `exp(xb)` are written out for `sp.nlcom`, which gives the same
# delta-method standard errors as Stata's `margins`; a sample average becomes
# one long expression (`poefit.average_expr`).
#
# Original code for this chapter: [`chap02.do`](original/chap02.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from poe_data import read_data, mc_csv
from poefit import Fit, average_expr, lc, mg, nl, sl, summ

food = read_data("food")

# %% [markdown]
# ## Examples 2.3–2.4a — The food expenditure data and the least squares estimates
#
# ```stata
# use food, clear
# summarize
# regress food_exp income
# ```

# %%
ex2_3 = summ(food, ["food_exp", "income"])
ex2_4a = sp.regress("food_exp ~ income", data=food)
print(ex2_4a.summary())

fig, ax = plt.subplots(figsize=(7, 4.5))
ax.scatter(food.income, food.food_exp, s=12)
grid = np.linspace(0, 35, 50)
ax.plot(grid, ex2_4a.params["Intercept"] + ex2_4a.params["income"] * grid, color="firebrick")
ax.set(xlabel="weekly income in $100", ylabel="weekly food expenditure in $",
       title="Figure 2.8: fitted regression line")
plt.show()

# %% [markdown]
# ## Example 2.4b — Prediction and the income elasticity
#
# ```stata
# lincom _b[_cons] + _b[income]*20
# margins, at(income=(10 20 30))
# margins, eyex(income) atmeans
# margins, eyex(income)
# ```

# %%
ex2_4b_pred20 = lc(sp.lincom(ex2_4a, "Intercept + 20*income"))
ex2_4b_margins = mg(sp.margins_at(ex2_4a, food, at={"income": [10, 20, 30]}))
xbar = food.income.mean()
ex2_4b_elas_mean = sl(sp.slopes(ex2_4a, "income", newdata=pd.DataFrame({"income": [xbar]}), slope="eyex"))
ex2_4b_elas_avg = sl(sp.avg_slopes(ex2_4a, "income", slope="eyex"))
yhat = ex2_4a.params["Intercept"] + ex2_4a.params["income"] * food.income
ex2_4b_elas_avg_sum = float((ex2_4a.params["income"] * food.income / yhat).mean())
print(f"predicted food expenditure at income $2000: {ex2_4b_pred20.params['est']:.4f}")
print(f"elasticity at the means: {ex2_4b_elas_mean.params['m1']:.4f}, "
      f"average elasticity: {ex2_4b_elas_avg.params['m1']:.4f}")

# %% [markdown]
# ## Example 2.5 — The variances and covariance of b1 and b2
#
# ```stata
# estat vce
# ```

# %%
V = ex2_4a.vcov()
ex2_5_var_b1, ex2_5_var_b2 = V.loc["Intercept", "Intercept"], V.loc["income", "income"]
ex2_5_cov = V.loc["Intercept", "income"]
print(V)

# %% [markdown]
# ## Example 2.6 — A quadratic house price model
#
# ```stata
# use br, clear
# regress price c.sqft#c.sqft
# margins, dydx(*) at(sqft=(2000 4000 6000))
# margins, eyex(*) at(sqft=(2000 4000 6000))
# margins, eyex(*)
# ```

# %%
br = read_data("br")
ex2_6_data = summ(br, ["price", "sqft"])
ex2_6 = sp.regress("price ~ I(sqft**2)", data=br)
print(ex2_6.summary())
b = "_b[I(sqft ** 2)]"
ex2_6_slope = mg(pd.concat([sp.margins(ex2_6, br, variables=["sqft"], at={"sqft": s})
                            for s in (2000, 4000, 6000)]))
elas = lambda s2: f"2*{b}*{float(s2)!r}/(_cons + {b}*{float(s2)!r})"
ex2_6_elas = sl(sp.slopes(ex2_6, "sqft", newdata=pd.DataFrame({"sqft": [2000.0, 4000.0, 6000.0]}), slope="eyex"))
ex2_6_elas_avg = sl(sp.avg_slopes(ex2_6, "sqft", slope="eyex"))
price2 = ex2_6.params["Intercept"] + ex2_6.params["I(sqft ** 2)"] * br.sqft ** 2
ex2_6_elas2_sum = float((2 * ex2_6.params["I(sqft ** 2)"] * br.sqft ** 2 / price2).mean())
print(pd.DataFrame({"slope": ex2_6_slope.params.values, "elasticity": ex2_6_elas.params.values},
                   index=[2000, 4000, 6000]))

# %% [markdown]
# ## Example 2.7 — A log-linear house price model
#
# ```stata
# generate lprice = ln(price)
# reg lprice sqft
# margins, at(sqft=(2000 4000)) expression(exp(xb()))
# margins, at(sqft=(2000 4000)) expression(exp(xb())) dydx(sqft)
# margins, at(sqft=(2000 4000)) expression(exp(xb())) eyex(sqft)
# margins, expression(exp(xb())) dydx(sqft)
# margins, expression(exp(xb())) eyex(sqft)
# ```

# %%
br["lprice"] = np.log(br.price)
ex2_7 = sp.regress("lprice ~ sqft", data=br)
print(ex2_7.summary())
ex2_7_pred = nl(*(sp.nlcom(ex2_7, f"exp(_cons + sqft*{s})") for s in (2000, 4000)))
ex2_7_slope = nl(*(sp.nlcom(ex2_7, f"sqft*exp(_cons + sqft*{s})") for s in (2000, 4000)))
ex2_7_elas = nl(*(sp.nlcom(ex2_7, f"sqft*{s}") for s in (2000, 4000)))
bs = ex2_7.params
ex2_7_me_sum = float((bs["sqft"] * np.exp(bs["Intercept"] + bs["sqft"] * br.sqft)).mean())
ex2_7_me_avg = lc(sp.nlcom(ex2_7, average_expr(f"sqft*exp(_cons + sqft*{float(s)!r})" for s in br.sqft)))
ex2_7_elas_avg = lc(sp.nlcom(ex2_7, f"sqft*{float(br.sqft.mean())!r}"))
print("predicted price at 2000 and 4000 sqft:", ex2_7_pred.params.round(3).tolist())

# %% [markdown]
# ## Examples 2.8–2.9 — An indicator variable: University Town
#
# ```stata
# regress price utown
# ttest price, by(utown)
# ```

# %%
utown = read_data("utown")
ex2_9 = sp.regress("price ~ utown", data=utown)
ex2_9_ttest = sp.ttest(utown, y="price", by="utown").statistic
print(ex2_9.summary())

# %% [markdown]
# ## Appendix 2A — Elasticities and slopes by the delta method
#
# ```stata
# nlcom _b[income]*xbar/(_b[_cons]+_b[income]*xbar)
# nlcom 2*_b[c.sqft#c.sqft]*(2000^2)/(_b[_cons]+_b[c.sqft#c.sqft]*(2000^2))
# nlcom _b[sqft]*exp(_b[_cons]+_b[sqft]*2000)
# ```

# %%
ex2a_1 = nl(sp.nlcom(ex2_4a, f"income*{float(xbar)!r}/(_cons + income*{float(xbar)!r})"))
ex2a_2 = nl(sp.nlcom(ex2_6, elas(2000.0 ** 2)))
ex2a_3 = nl(sp.nlcom(ex2_7, "sqft*exp(_cons + sqft*2000)"))

# %% [markdown]
# ## Appendix 2B — Monte Carlo experiments (POE5 Appendix 2H)
#
# y = 100 + 10 x + e with e ~ N(0, 50²) and N = 40: first with x fixed at 10
# for half the sample and 20 for the other half, then with x = 15 + 1.6 z
# random. `poe_data.mc_csv` draws the standard normals once, and both
# programs build the samples from them, so the replications are identical
# (1,000 of them; the book uses 10,000 Stata draws). Replication 1 is the
# single sample of the text.

# %%
for k, design in enumerate(("fixed_x", "random_x"), start=1):
    mc = pd.read_csv(mc_csv(f"ch02_{design}", x="random" if design == "random_x" else "fixed"))
    mc["x"] = np.where(mc.i > 20, 20.0, 10.0) if design == "fixed_x" else 15 + 1.6 * mc.z
    mc["y"] = 100 + 10 * mc.x + 50 * mc.u
    globals()[f"ex2b_{k}_{design}_sample"] = sp.regress("y ~ x", data=mc[mc.rep == 1])
    rows = []
    for _, d in mc.groupby("rep"):
        r = sp.regress("y ~ x", data=d)
        sig2 = float((np.asarray(r.residuals()) ** 2).sum() / (len(d) - 2))
        rows.append((r.params["Intercept"], r.params["x"], sig2, r.std_errors["x"]))
    draws = pd.DataFrame(rows, columns=["b1r", "b2r", "sig2r", "b2ser"])
    for v in draws:
        globals()[f"ex2b_{k}_{design}_{v}"] = Fit(pd.Series({"mean": draws[v].mean()}),
                                             pd.Series({"mean": draws[v].std(ddof=1)}))
    print(design, draws.agg(["mean", "std"]).round(4).to_dict())
