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
# # Chapter 6 — Further Inference in Multiple Regression
#
# Colonescu, *Principles of Econometrics with R*, Chapter 6, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# `car::linearHypothesis(mod, c(...))` is `sp.test(mod, [...])` (Stata
# `test`); `lmtest::resettest(mod, power=2, type="fitted")` is
# `sp.estat(mod, "ovtest", powers=2)` and `power=2:3` is `powers=3`;
# `car::vif` is `sp.estat(mod, "vif")`.
#
# **AIC and BIC.** R's `AIC()`/`BIC()` count the error variance as a
# parameter (`K + 1`), Stata's `estat ic` and StatsPAI do not (`K`), so
# the book's values are larger by 2 (AIC) and by `log(N)` (BIC). The log
# likelihood is the same.
#
# Original code for this chapter:
# [`ch06_further-inference-in-multiple-regression.R`](original/ch06_further-inference-in-multiple-regression.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from rp_data import read_data
from rpfit import scalars

andy = read_data("andy")

# %% [markdown]
# ## 6.1 Joint hypotheses and the F statistic
#
# Testing that advertising has no effect in `sales ~ price + advert +
# I(advert^2)`: the F statistic from the restricted and unrestricted sums
# of squared errors, and the same test with `linearHypothesis`.

# %%
mod1 = sp.regress("sales ~ price + advert + I(advert**2)", data=andy)
mod2 = sp.regress("sales ~ price", data=andy)
sse = lambda m: float((np.asarray(m.residuals()) ** 2).sum())
N, K, J = len(andy), 4, 2
fval = ((sse(mod2) - sse(mod1)) / J) / (sse(mod1) / (N - K))
lh = sp.test(mod1, ["advert = 0", "I(advert ** 2) = 0"])
sec6_1 = scalars(SSEu=sse(mod1), SSEr=sse(mod2), fval=fval, pval=1 - stats.f.cdf(fval, J, N - K),
                 fcr=stats.f.ppf(0.95, J, N - K), F_lh=lh["statistic"], p_lh=lh["pvalue"])
print(sec6_1.params)

# %% [markdown]
# The overall F statistic and the rest of `broom::glance(mod1)`.

# %%
g = mod1.glance().iloc[0]
sec6_1_glance = scalars(rsq=mod1.r2, adjrsq=mod1.r2_adj, sighat=np.sqrt(sse(mod1) / mod1.df_resid),
                        F=g["f_statistic"], logL=g["log_likelihood"], AIC=g["aic"], BIC=g["bic"])
print(sec6_1_glance.params)

# %% [markdown]
# ## 6.2 Testing simultaneous hypotheses
#
# `advert + 3.8*I(advert^2) = 1` (optimal advertising of 1,900 dollars)
# and `(Intercept) + 6*price + 1.9*advert + 3.61*I(advert^2) = 80`.

# %%
sec6_2 = sp.test(mod1, ["advert + 3.8*I(advert ** 2) = 1",
                        "Intercept + 6*price + 1.9*advert + 3.61*I(advert ** 2) = 80"])
print(sec6_2["statistic"], sec6_2["pvalue"])

# %% [markdown]
# ## 6.3–6.4 Omitted and irrelevant variables

# %%
edu = read_data("edu_inc")
sec6_3_correct = sp.regress("faminc ~ he + we", data=edu)
sec6_3_omitted = sp.regress("faminc ~ he", data=edu)
sec6_4_correct = sp.regress("faminc ~ he + we + kl6", data=edu)
sec6_4_irrelevant = sp.regress("faminc ~ he + we + kl6 + xtra_x5 + xtra_x6", data=edu)

# %% [markdown]
# ## 6.5 Model selection criteria
#
# R², adjusted R², AIC and BIC of the four *faminc* models (Stata's
# convention for AIC and BIC; see the note above), then the RESET tests
# of `faminc ~ he + we + kl6` with the squared fitted values and with
# their squares and cubes.

# %%
rows = {}
for j, m in enumerate([sec6_3_omitted, sec6_3_correct, sec6_4_correct, sec6_4_irrelevant], 1):
    g = m.glance().iloc[0]
    rows.update({f"rsq{j}": m.r2, f"adjrsq{j}": m.r2_adj, f"aic{j}": g["aic"], f"bic{j}": g["bic"]})
sec6_5 = scalars(**rows)
sec6_5_reset2 = sp.estat(sec6_4_correct, "ovtest", powers=2, print_results=False)
sec6_5_reset23 = sp.estat(sec6_4_correct, "ovtest", powers=3, print_results=False)
print(pd.Series(rows).values.reshape(4, 4))
print(sec6_5_reset2["statistic"], sec6_5_reset23["statistic"])

# %% [markdown]
# ## 6.6 Collinearity
#
# The *cars* data: `mpg ~ cyl`, `mpg ~ cyl + eng + wgt` and the variance
# inflation factors of the second model.

# %%
cars = read_data("cars")
sec6_6_simple = sp.regress("mpg ~ cyl", data=cars)
sec6_6 = sp.regress("mpg ~ cyl + eng + wgt", data=cars)
vif = sp.estat(sec6_6, "vif", print_results=False)["vif_table"].set_index("variable")["VIF"]
sec6_6_vif = scalars(**vif.to_dict())
print(vif)

# %% [markdown]
# ## 6.7 Prediction
#
# The 95% prediction interval for sales at a price of 6 dollars and
# advertising of 1,900 dollars.

# %%
p = mod1.predict(newdata=pd.DataFrame({"price": [6], "advert": [1.9]}), what="prediction")
sec6_7 = scalars(fit=p["yhat"].iloc[0], lwr=p["lower"].iloc[0], upr=p["upper"].iloc[0])
print(sec6_7.params)
