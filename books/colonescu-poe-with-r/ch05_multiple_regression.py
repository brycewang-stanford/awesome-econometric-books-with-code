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
# Colonescu, *Principles of Econometrics with R*, Chapter 5, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# `effects::effect("price", mod1)` is `sp.predictions` at the book's price
# grid with `advert` at its mean (Stata `margins, at(price=(5 5.5 6))
# atmeans`). A linear combination `t(A) %*% coef(mod1)` with its standard
# error is `sp.lincom`; `car::linearHypothesis` is `sp.test`; the
# delta-method interval of a non-linear function is `sp.nlcom`.
#
# StatsPAI writes an interaction `educ:exper` right after the main effects
# of the formula `educ*exper + I(exper**2)`; R moves interactions to the
# end, so positions such as `coef(mod4)[[4]]` differ. Coefficients are
# taken by name here, as in the book's second version of the calculation.
#
# Original code for this chapter:
# [`ch05_multiplereg.R`](original/ch05_multiplereg.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from rp_data import read_data
from rpfit import lc, nl, scalars, sl, summ

andy = read_data("andy")

# %% [markdown]
# ## 5.2 Big Andy's hamburger sales
#
# Summary statistics (`broom::tidy(andy)`: mean, sd, median, min, max),
# `lm(sales ~ price + advert)`, the partial effect of `price` at 5, 5.5
# and 6 dollars, and the quadratic model `sales ~ price + advert +
# I(advert^2)`.

# %%
sec5_2_summ = summ(andy, ["sales", "price", "advert"])
mod1 = sp.regress("sales ~ price + advert", data=andy)
sec5_2 = mod1
grid = pd.DataFrame({"price": [5, 5.5, 6], "advert": andy.advert.mean()})
sec5_2_effect = sl(sp.predictions(mod1, newdata=grid))
mod2 = sp.regress("sales ~ price + advert + I(advert**2)", data=andy)
sec5_2_quad = mod2
print(mod1.summary())
print(sec5_2_effect.params.values)

# %% [markdown]
# ## 5.3 Interval estimation
#
# The covariance matrix of the coefficients, the error variance, the sums
# of squares, the 95% intervals for `price` and `advert`, and the 90%
# interval for `-0.4*b2 + 0.8*b3`.

# %%
V = mod1.vcov()
ehat = np.asarray(mod1.residuals())
SSE = float(ehat @ ehat)
SST = float(((andy.sales - andy.sales.mean()) ** 2).sum())
sec5_3_vcov = scalars(varb1=V.iloc[0, 0], varb2=V.iloc[1, 1], varb3=V.iloc[2, 2], covb1b2=V.iloc[0, 1],
                      covb1b3=V.iloc[0, 2], covb2b3=V.iloc[1, 2], sighat2=SSE / mod1.df_resid,
                      SSE=SSE, SST=SST, SSR=SST - SSE)
ci = mod1.conf_int()
sec5_3_ci = scalars(lowb2=ci.loc["price"].iloc[0], upb2=ci.loc["price"].iloc[1],
                    lowb3=ci.loc["advert"].iloc[0], upb3=ci.loc["advert"].iloc[1])
L = sp.lincom(mod1, "-0.4*price + 0.8*advert", alpha=0.10)
sec5_3_L = lc(L)
sec5_3_L_ci = scalars(lowbL=L["ci"][0], upbL=L["ci"][1])
print(V, sec5_3_L_ci.params)

# %% [markdown]
# ## 5.4 Hypothesis testing
#
# Two-tail tests of `b2 = 0` and `b3 = 0`, the left-tail test of `b2 >= 0`,
# the right-tail test of `b3 <= 1`, the right-tail test of `-0.2*b2 -
# 0.5*b3 <= 0`, and `linearHypothesis(mod1, "-0.2*price = 0.5*advert")`.

# %%
df = mod1.df_resid
tp, ta = sp.lincom(mod1, "price"), sp.lincom(mod1, "advert")
ta1 = sp.lincom(mod1, "advert - 1")
tA = sp.lincom(mod1, "-0.2*price - 0.5*advert")
F = sp.test(mod1, "-0.2*price = 0.5*advert")
sec5_4 = scalars(t_price=tp["statistic"], p_price=tp["pvalue"], t_advert=ta["statistic"], p_advert=ta["pvalue"],
                 p_left_price=stats.t.cdf(tp["statistic"], df),
                 t_advert1=ta1["statistic"], p_advert1=1 - stats.t.cdf(ta1["statistic"], df),
                 t_A=tA["statistic"], p_A=1 - stats.t.cdf(tA["statistic"], df),
                 F=F["statistic"], p_F=F["pvalue"])
print(sec5_4.params)

# %% [markdown]
# ## 5.5 Polynomial regression
#
# In the quadratic model, the marginal effect of advertising at 0.5 and 2
# (thousand dollars), `b3 + 2*b4*a`, and the optimal advertising level
# `(1 - b3)/(2*b4)` with its delta-method 95% interval.

# %%
sec5_5_dsda = nl(sp.lincom(mod2, "advert + 1*I(advert ** 2)"), sp.lincom(mod2, "advert + 4*I(advert ** 2)"))
sec5_5_opt = nl(sp.nlcom(mod2, "(1 - _b[advert])/(2*_b[I(advert ** 2)])"))
print(sec5_5_dsda.params.values, sec5_5_opt.params.values)

# %% [markdown]
# ## 5.6 Interaction terms
#
# `lm(pizza ~ age*income)` and the marginal effect of age at incomes of 25
# and 90 (thousand dollars); then the wage equation `log(wage) ~
# educ*exper + I(exper^2)` and the percentage effect of experience at the
# mean education and experience, `100*(b_exper + b_int*meduc +
# 2*b_sq*mexper)`.

# %%
pizza = read_data("pizza4")
sec5_6_pizza = sp.regress("pizza ~ age*income", data=pizza)
sec5_6_dpda = nl(*(sp.lincom(sec5_6_pizza, f"age + {i}*age:income") for i in (25, 90)))
cps = read_data("cps4_small")
sec5_6_wage = sp.regress("np.log(wage) ~ educ*exper + I(exper**2)", data=cps)
me, mx = cps.educ.mean(), cps.exper.mean()
sec5_6_pdwdex = lc(sp.lincom(sec5_6_wage, f"100*exper + {float(100 * me)!r}*educ:exper + {float(200 * mx)!r}*I(exper ** 2)"))
print(sec5_6_dpda.params.values, sec5_6_pdwdex.params.values)

# %% [markdown]
# ## 5.7 Goodness of fit
#
# R² of the basic model and the `anova()` sums of squares of `price`,
# `advert` (sequential) and the residuals.

# %%
ss_price = SST - float((np.asarray(sp.regress("sales ~ price", data=andy).residuals()) ** 2).sum())
sec5_7 = scalars(rsq=mod1.r2, ss_price=ss_price, ss_advert=SST - SSE - ss_price, ss_resid=SSE)
print(sec5_7.params)
