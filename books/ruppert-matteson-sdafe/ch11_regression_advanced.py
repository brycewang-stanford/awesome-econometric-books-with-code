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
# # Chapter 11 — Regression: advanced topics
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 11
# (`regression-AdvancedTopics.R`), with StatsPAI. Stata reference:
# [`stata/ch11.do`](stata/ch11.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `nls(y ~ f(x, b), start=)` | `sp.nls("y ~ f(x, {b})", start=)` | `nl (y = f(x, {b=start}))` |
# | `nls(..., weights=w)` | `sp.nls` on the model multiplied by `sqrt(w)` | `nl` on the same transformed model |
# | `glm(..., family="binomial")` | `sp.logit` | `logit` |
# | `MASS::boxcox(lm(...))` | `sp.boxcox` | `boxcox y x, model(lhsonly)` |
# | `lm` | `sp.regress` | `regress` |
#
# Weighted least squares on `sqrt(w) y = sqrt(w) f(x, b)` is the
# estimator `nls(..., weights = w)` computes; `sp.nls` takes no
# weights, so both sides fit the transformed model.
#
# **Not covered.** `stepAIC` on the logit models (no AIC search in
# Stata), the simulated data of the Box–Cox illustration, and plots.
#
# Original code for this chapter:
# [`regression-AdvancedTopics.R`](original/regression-AdvancedTopics.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sd_data import frame
from sdfit import scalars

PARITY_NOTES = {
    "ex11_3_quad": "StatsPAI difference: sp.nls stops before the minimum of the sum of squares (4.66855883 against "
                   "Stata's 4.66855761; the parameters multiply T, T^2 and T^3, of very different scales)",
    "ex11_3_cubic": "StatsPAI difference: sp.nls stops at a sum of squares of 0.536763, Stata's nl reaches 0.532142 "
                    "(the parameter of T^4 is -4.3e-6); started from Stata's estimates sp.nls stays there, and a "
                    "tighter tol= does not move it",
    "ex11_3_spline": "StatsPAI difference: sp.nls stops before the minimum (sum of squares 0.50273630170 against "
                     "Stata's 0.50273629963)",
}

# %% [markdown]
# ## Bond prices: nonlinear least squares for the yield

# %%
bond = frame("bondprices")
ex11_1_bond = sp.nls("price ~ 1000*exp(-{r}*maturity)", bond, start={"r": 0.04})
ex11_1_bond.summary()

# %% [markdown]
# ## Default frequencies by rating: log-linear OLS, NLS and transform-both-sides

# %%
dd = frame("DefaultData")
dd["freq2"] = dd.freq / 100
pos = dd[dd.freq > 0].assign(y=lambda t: np.log(t.freq2))
ex11_2_bow = sp.regress("y ~ rating", pos)
ex11_2_nls = sp.nls("freq2 ~ exp({b1} + {b2}*rating)", dd, start={"b1": -5, "b2": 0.5})
dd["sfreq2"] = np.sqrt(dd.freq2)
ex11_2_tbs = sp.nls("sfreq2 ~ exp({b1}/2 + {b2}*rating/2)", dd, start={"b1": -6, "b2": 0.5})
ex11_2_bow.summary(), ex11_2_nls.summary(), ex11_2_tbs.summary()

# %% [markdown]
# ## STRIPS prices: forward-rate curves (quadratic, cubic, spline with a knot at 15)

# %%
st = frame("strips_dec95").sort_values("T").reset_index(drop=True)
st["T2"], st["T3"], st["T4"] = st["T"] ** 2, st["T"] ** 3, st["T"] ** 4
st["S3"] = np.where(st["T"] > 15, (st["T"] - 15) ** 3, 0.0)
ex11_3_quad = sp.nls("price ~ 100*exp(-{beta0}*T - {beta1}*T2/2 - {beta2}*T3/3)", st,
                     start={"beta0": 0.03, "beta1": 0, "beta2": 0})
ex11_3_cubic = sp.nls("price ~ 100*exp(-{beta0}*T - {beta1}*T2/2 - {beta2}*T3/3 - {beta3}*T4/4)", st,
                      start={"beta0": 0.03, "beta1": 0, "beta2": 0, "beta3": 0})
ex11_3_spline = sp.nls("price ~ 100*exp(-{beta0}*T - {beta1}*T2/2 - {beta2}*T3/3 - {beta3}*S3/3)", st,
                       start={"beta0": 0.047, "beta1": 0.0024, "beta2": 0, "beta3": -0.00007})
ex11_3_quad.summary(), ex11_3_cubic.summary(), ex11_3_spline.summary()

# %% [markdown]
# ## Credit card applications: logistic regression (age > 18)

# %%
cc = frame("CreditCard")
cc = cc[cc.age > 18].copy()
cc["card1"] = (cc.card == "yes").astype(float)
cc["lreports"] = np.log(cc.reports + 1)
cc["lshare"] = np.log(cc.share)
cc["owneryes"] = (cc.owner == "yes").astype(float)
ex11_4_logit = sp.logit("card1 ~ lreports + income + lshare + age + owneryes + dependents + months", cc)
for v in ["lreports", "income", "lshare", "dependents"]:
    cc[v + "_c"] = cc[v] - cc[v].mean()
ex11_4_logit_c = sp.logit("card1 ~ lreports_c + income_c + lshare_c + dependents_c", cc)
ex11_4_logit.summary(), ex11_4_logit_c.summary()

# %% [markdown]
# ## Interest rates: the CKLS drift by NLS, the variance function, weighted NLS

# %%
ir = frame("Irates")
r1 = ir.r1.to_numpy(float)
ck = pd.DataFrame({"delta_r1": np.diff(r1), "lag_r1": r1[:-1]})
ex11_5_ckls = sp.nls("delta_r1 ~ {a}*({theta} - lag_r1)", ck, start={"a": 0.01, "theta": 5})
ck["res_sq"] = np.asarray(ex11_5_ckls.residuals(), float) ** 2
ex11_5_var = sp.nls("res_sq ~ {A}*lag_r1^{B}", ck, start={"A": 0.2, "B": 0.5})
ck["sw"] = 1 / np.sqrt(ex11_5_var.params["A"] * ck.lag_r1 ** ex11_5_var.params["B"])
ck["sw_delta"] = ck.sw * ck.delta_r1
ex11_5_wt = sp.nls("sw_delta ~ sw*{a}*({theta} - lag_r1)", ck, start={"a": 0.01, "theta": 5})
ex11_5_ckls.summary(), ex11_5_var.summary(), ex11_5_wt.summary()

# %% [markdown]
# ## House prices: linear model, Box–Cox, square-root model and air-conditioning logit
#
# R's `price ~ .` turns the yes/no factors into dummies for "yes".

# %%
hp = frame("HousePrices")
yes = ["driveway", "recreation", "fullbase", "gasheat", "aircon", "prefer"]
for v in yes:
    hp[v] = (hp[v] == "yes").astype(float)
xs = ["lotsize", "bedrooms", "bathrooms", "stories", "driveway", "recreation", "fullbase", "gasheat",
      "aircon", "garage", "prefer"]
ex11_6_house = sp.regress("price ~ " + " + ".join(xs), hp)
bc = sp.boxcox("price ~ " + " + ".join(xs), hp)
ex11_6_lambda = float(bc.lambda_)
hp["price_bc"] = (hp.price ** 0.5 - 1) / 0.5
ex11_6_house_sqrt = sp.regress("price_bc ~ " + " + ".join(xs), hp)
ex11_6_aircon = sp.logit("aircon ~ price + " + " + ".join(x for x in xs if x != "aircon"), hp)
ex11_6_house.summary(), ex11_6_lambda, ex11_6_house_sqrt.summary(), ex11_6_aircon.summary()
