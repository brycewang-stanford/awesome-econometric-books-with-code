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
# # Chapter 11 — Non-Compliance and Instruments
#
# Facure, *Causal Inference in Python* (O'Reilly, 2023), Chapter 11, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# A randomised offer of a "prime" credit card that not every eligible
# customer takes up. The offer is an instrument: the intention-to-treat
# effect divided by the compliance rate is the local average treatment
# effect (LATE) of the card for compliers. The chapter builds 2SLS by hand,
# writes its standard error, adds covariates and a second instrument, and
# ends with a fuzzy regression discontinuity (the card is offered above a
# balance of 5,000) estimated as IV.
#
# The causal-graph cells (graphviz) are left out, and the bootstrap of the
# discontinuity estimate is run but not compared.
#
# Original code for this chapter:
# [`11-Non-Compliance-and-Instruments.ipynb`](original/causal-inference-in-python/11-Non-Compliance-and-Instruments.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from cip_data import read
from cipfit import coef, scalars

# %%
df = read("prime_card.csv")
print(df.head())

# %% [markdown]
# ## Intention to treat, first stage, reduced form, LATE
#
# ```stata
# regress pv prime_elegible        // ITT = reduced form
# regress pv prime_card            // biased
# regress prime_card prime_elegible // first stage
# ```

# %%
ex11_1 = sp.regress("pv ~ prime_elegible", data=df)
ex11_2 = sp.regress("pv ~ prime_card", data=df)
first_stage = sp.regress("prime_card ~ prime_elegible", data=df)
# Nobody takes the card without the offer, so the first-stage intercept is 0
# up to rounding (1e-16 here, 1e-14 in Stata): only the slope is compared.
ex11_3 = coef(first_stage, {"prime_elegible": "prime_elegible"})
red_form = ex11_1
late = red_form.params["prime_elegible"] / first_stage.params["prime_elegible"]
shares = df.groupby("categ").size() / len(df)
tau_categ = df.groupby("categ")["tau"].mean()
print("LATE:", late)
print(shares, tau_categ, sep="\n")
ex11_4 = scalars(true_tau=df["tau"].mean(), late=late,
                 **{f"share_{k}": v for k, v in shares.items()},
                 **{f"tau_{k}": v for k, v in tau_categ.items()})

# %% [markdown]
# ## 2SLS by hand, its standard error, and `sp.ivreg`
#
# The second stage regresses pv on the first-stage fitted values; its
# standard errors are wrong because the residuals must use the actual card.
# The book's formula: SE = σ(e_IV) / (compliance × σ(Z) × √n).
#
# ```stata
# predict double phat     // after the first stage
# regress pv phat
# ivregress 2sls pv (prime_card = prime_elegible)
# ```

# %%
iv_regr = sp.regress("pv ~ prime_card", data=df.assign(prime_card=np.asarray(first_stage.predict(df))))
ex11_5 = iv_regr
Z = df["prime_elegible"]
T = df["prime_card"]
n = len(df)
e_iv = df["pv"] - np.asarray(iv_regr.predict(df))
compliance = np.cov(T, Z)[0, 1] / Z.var()
se = np.std(e_iv) / (compliance * np.std(Z) * np.sqrt(n))
print("SE IV:", se, " 95% CI:", [late - 2 * se, late + 2 * se])
ex11_6 = scalars(compliance=compliance, se=se)

iv_model = sp.ivreg("pv ~ (prime_card ~ prime_elegible)", data=df)
ex11_7 = iv_model
print(iv_model.summary())

x = np.linspace(0.01, 1, 50)
effect = iv_regr.params["prime_card"]
se_formula_iv = lambda c: np.std(e_iv) / (c * np.std(Z) * np.sqrt(n))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
ax1.plot(x, effect - se_formula_iv(x) * 2, ls=":", color="0", label="SE x2")
ax1.plot(x, effect + se_formula_iv(x) * 2, ls=":", color="0")
ax1.hlines(effect, 0, 1, ls="-.", label="LATE")
ax1.set_ylim(-(effect + 100), (effect + 100) * 2)
ax1.set_xlabel("Compliance")
ax1.legend()
x = np.linspace(0.2, 1, 50)
ax2.plot(x, 1 / x ** 2)
ax2.set_xlabel("Compliance")
ax2.set_ylabel("N_IV / N")
plt.show()

# %% [markdown]
# ## More instruments and covariates
#
# The book's second model uses linearmodels' default robust covariance
# (HC0); the third the unadjusted one.
#
# ```stata
# ivregress 2sls pv (prime_card = prime_elegible credit_score), vce(robust)
# ivregress 2sls pv income age (prime_card = prime_elegible credit_score)
# ```

# %%
ex11_8 = sp.ivreg("pv ~ (prime_card ~ prime_elegible + credit_score)", data=df, robust="hc0")
iv_cov = sp.ivreg("pv ~ (prime_card ~ prime_elegible + credit_score) + income + age", data=df)
print(iv_cov.summary())
# sp.ivreg lists the exogenous regressors first, ivregress the instrumented one
ex11_9 = coef(iv_cov, {t: t for t in ["prime_card", "income", "age", "Intercept"]})

first_stage = sp.regress("prime_card ~ prime_elegible + credit_score + income + age", data=df)
ex11_10 = sp.regress("pv ~ prime_card + income + age",
                     data=df.assign(prime_card=np.asarray(first_stage.predict(df))))

# %% [markdown]
# The same with matrices, and the book's standard-error formula with
# covariates: σ(e) / (σ(t̃) √(n R²₁)), t̃ the card net of the covariates and
# R²₁ the first stage's R².

# %%
def add_intercept(x):
    return np.concatenate([np.ones((x.shape[0], 1)), x], axis=1)


Zm = add_intercept(df[["prime_elegible", "credit_score", "income", "age"]].values)
Xm = add_intercept(df[["prime_card", "income", "age"]].values)
Y = df[["pv"]].values
X_hat = Zm.dot(np.linalg.inv(Zm.T.dot(Zm)).dot(Zm.T).dot(Xm))
b_iv = np.linalg.inv(X_hat.T.dot(X_hat)).dot(X_hat.T).dot(Y)
e_hat_iv = Y - Xm.dot(b_iv)
var = e_hat_iv.var() * np.diag(np.linalg.inv(X_hat.T.dot(X_hat)))
t_tilde = np.asarray(sp.regress("prime_card ~ income + age", data=df).residuals())
se_formula = e_hat_iv.std() / (t_tilde.std() * np.sqrt(n * first_stage.r2))
print("b_iv:", b_iv[1, 0], " se:", np.sqrt(var[1]), " formula se:", se_formula)
ex11_11 = scalars(b_iv=b_iv[1, 0], se=np.sqrt(var[1]), se_formula=se_formula)

# %% [markdown]
# ## Fuzzy regression discontinuity as IV
#
# The card is offered to customers with a balance above 5,000. The jump in
# pv at the threshold divided by the jump in card take-up is the LATE for
# compliers at the threshold.
#
# ```stata
# gen double b = balance - 5000
# gen byte above = b > 0
# regress pv i.above##c.b
# ```

# %%
df_dd = read("prime_card_discontinuity.csv")
centered = df_dd.assign(balance=df_dd["balance"] - 5000)
m = sp.regress("pv ~ balance*I(balance>0)", data=centered)
ex11_12 = m
print(m.summary())


def rdd_iv(data, y, t, r, cutoff):
    centered_df = data.assign(**{r: data[r] - cutoff})
    compliance = sp.regress(f"{t} ~ {r}*I({r}>0)", data=centered_df)
    itte = sp.regress(f"{y} ~ {r}*I({r}>0)", data=centered_df)
    param = f"I({r} > 0)[T.True]"
    return itte.params[param] / compliance.params[param]


late_rd = rdd_iv(df_dd, y="pv", t="prime_card", r="balance", cutoff=5000)
true_rd = df_dd.round({"balance": -2}).query("balance==5000 & categ=='complier'")["tau"].mean()
print("RDD-IV LATE:", late_rd, " true complier effect at 5000:", true_rd)
ex11_13 = scalars(late=late_rd, true=true_rd)

np.random.seed(123)
boot = [rdd_iv(df_dd.sample(frac=1, replace=True), y="pv", t="prime_card", r="balance", cutoff=5000)
        for _ in range(200)]
print("bootstrap 95% CI (not compared):", np.percentile(boot, [2.5, 97.5]))
