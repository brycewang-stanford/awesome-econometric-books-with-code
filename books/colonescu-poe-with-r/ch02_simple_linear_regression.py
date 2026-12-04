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
# Colonescu, *Principles of Econometrics with R*, Chapter 2, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch02.do`](stata/ch02.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# R's `lm(y ~ x, data)` is `sp.regress("y ~ x", data=)`; `predict(mod,
# newdata)` is `sp.predictions(mod, newdata)`, which also gives the
# standard error of the predicted mean (Stata `margins, at()`), and
# `vcov(mod)` is `mod.vcov()`.
#
# Original code for this chapter:
# [`ch02_simplelm.R`](original/ch02_simplelm.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from rp_data import read_data, sim
from rpfit import nl, scalars, sl

food = read_data("food")
br = read_data("br")
utown = read_data("utown")

# %% [markdown]
# ## 2.3 Estimating a linear regression
#
# ```r
# mod1 <- lm(food_exp ~ income, data = food)
# ```
# Stata: `regress food_exp income`.

# %%
sec2_3 = sp.regress("food_exp ~ income", data=food)
print(sec2_3.summary())

# %% [markdown]
# ## 2.4 Prediction
#
# ```r
# newx <- data.frame(income = c(20, 25, 27)); predict(mod1, newx)
# ```
# Stata: `margins, at(income=(20 25 27))`.

# %%
sec2_4 = sl(sp.predictions(sec2_3, newdata=pd.DataFrame({"income": [20, 25, 27]})))
print(sec2_4.params)

# %% [markdown]
# ## 2.5 Repeated samples
#
# The book draws 50 subsamples of 38 households with replacement and
# averages the 50 slopes. R's `sample()` draws cannot be reproduced
# outside R, so the row numbers are drawn once in `rp_data.py` and both
# programs use them; the average differs from the book's 10.2.

# %%
draws = sim("sim_ch02_subsamples")
b2s = [sp.regress("food_exp ~ income", data=food.iloc[g["row"].to_numpy() - 1]).params["income"]
       for _, g in draws.groupby("rep")]
sec2_5_meanb2 = float(np.mean(b2s))
print(sec2_5_meanb2)

# %% [markdown]
# ## 2.6 Variances and covariance of the coefficients
#
# ```r
# vcov(mod1)[1, 1]; vcov(mod1)[2, 2]; vcov(mod1)[1, 2]
# ```

# %%
V = sec2_3.vcov()
sec2_6 = scalars(varb1=V.iloc[0, 0], varb2=V.iloc[1, 1], covb1b2=V.iloc[0, 1])
print(V)

# %% [markdown]
# ## 2.7 Non-linear relationships
#
# The quadratic house-price model `lm(price ~ I(sqft^2), data = br)`:
# marginal effects `2*b2*sqft` and elasticities `2*b2*sqft^2/price` at
# 2,000, 4,000 and 6,000 square feet. `sp.nlcom` adds the delta-method
# standard errors (Stata `nlcom`).

# %%
sec2_7_quad = sp.regress("price ~ I(sqft**2)", data=br)
b2 = "_b[I(sqft ** 2)]"
sec2_7_slope = nl(*(sp.nlcom(sec2_7_quad, f"2*{b2}*{s}") for s in (2000, 4000, 6000)))
sec2_7_elast = nl(*(sp.nlcom(sec2_7_quad, f"2*{b2}*{s}*{s}/(_cons + {b2}*{s}^2)")
                    for s in (2000, 4000, 6000)))
print(sec2_7_slope.params.values, sec2_7_elast.params.values)

# %% [markdown]
# The log-linear model `lm(log(price) ~ sqft, data = br)`: the slope at
# the median price, `median(price)*b2`, and the elasticity
# `sqft*b2`, where `sqft` is the size predicted for that price; then the
# elasticities at a price of 100,000 and at 2,000, 3,000 and 4,000 square
# feet.

# %%
sec2_7_loglin = sp.regress("np.log(price) ~ sqft", data=br)
pmed = float(br["price"].median())
sec2_7_dydx = nl(sp.nlcom(sec2_7_loglin, f"{pmed!r}*_b[sqft]"))
sec2_7_elast_med = nl(sp.nlcom(sec2_7_loglin, f"log({pmed!r}) - _cons"))
sec2_7_elast_loglin = nl(sp.nlcom(sec2_7_loglin, "log(100000) - _cons"),
                         *(sp.nlcom(sec2_7_loglin, f"_b[sqft]*{s}") for s in (2000, 3000, 4000)))
print(sec2_7_elast_loglin.params.values)

# %% [markdown]
# ## 2.8 Indicator variables
#
# The mean price in each neighbourhood and `lm(price ~ utown, data = utown)`.

# %%
sec2_8_means = scalars(price0bar=utown.loc[utown.utown == 0, "price"].mean(),
                       price1bar=utown.loc[utown.utown == 1, "price"].mean())
sec2_8 = sp.regress("price ~ utown", data=utown)
print(sec2_8_means.params, sec2_8.params)

# %% [markdown]
# ## 2.9 Monte Carlo simulation
#
# One sample of 40 observations with `x` equal to 10 or 20, `b1 = 100`,
# `b2 = 10` and `sd(e) = 50`; then 1,000 samples with `x = food$income`,
# keeping the slope of each. The normal draws come from `rp_data.py`
# (sample 0 for the single sample, 1–1,000 for the experiment).

# %%
mc = sim("sim_ch02_mc")
e0 = mc.loc[mc.rep == 0, "e"].to_numpy()
one = pd.DataFrame({"x": np.r_[np.full(20, 10.0), np.full(20, 20.0)]})
one["y"] = 100 + 10 * one["x"] + 50 * e0
sec2_9_one = sp.regress("y ~ x", data=one)

x = food["income"].to_numpy()
vb2 = []
for r, g in mc[mc.rep > 0].groupby("rep"):
    d = pd.DataFrame({"x": x, "y": 100 + 10 * x + 50 * g["e"].to_numpy()})
    vb2.append(sp.regress("y ~ x", data=d).params["x"])
sec2_9_mc = scalars(mb2=np.mean(vb2), seb2=np.std(vb2, ddof=1))
print(sec2_9_one.params.values, sec2_9_mc.params.values)
