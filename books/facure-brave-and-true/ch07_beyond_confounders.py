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
# # Chapter 7 — Beyond Confounders
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 7](https://matheusfacure.github.io/python-causality-handbook/07-Beyond-Confounders.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# Good controls (predictors of the outcome) shrink standard errors, bad
# controls (predictors of the treatment only) inflate them, and controls
# that are themselves caused by the treatment (mediators, colliders) bias
# the estimate.
#
# Original code for this chapter:
# [`07-Beyond-Confounders.ipynb`](original/causal-inference-for-the-brave-and-true/07-Beyond-Confounders.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import read
from fbfit import scalars, slope

# %% [markdown]
# ## Good controls
#
# ```stata
# regress payments email
# regress email credit_limit risk_score        // residualise the treatment
# regress payments credit_limit risk_score     // and the outcome
# regress res_payments res_email
# regress payments email credit_limit risk_score
# ```

# %%
data = read("collections_email.csv")
print("Difference in means:",
      data.query("email==1")["payments"].mean() - data.query("email==0")["payments"].mean())
ex7_1 = sp.regress("payments ~ email", data=data)
print(ex7_1.summary())

# %%
model_email = sp.regress("email ~ credit_limit + risk_score", data=data)
model_payments = sp.regress("payments ~ credit_limit + risk_score", data=data)
residuals = pd.DataFrame(dict(res_payments=data["payments"] - model_payments.fitted_values(),
                              res_email=data["email"] - model_email.fitted_values()))
model_treatment = sp.regress("res_payments ~ res_email", data=residuals)
# the intercept is zero by construction (1e-13): compare the slope
ex7_2 = slope(model_treatment, "res_email")

print("Payments Variance", np.var(data["payments"]))
print("Payments Residual Variance", np.var(residuals["res_payments"]))
print("Email Variance", np.var(data["email"]))
print("Email Residual Variance", np.var(residuals["res_email"]))
ex7_2_var = scalars(var_payments=np.var(data["payments"]), var_res_payments=np.var(residuals["res_payments"]),
                    var_email=np.var(data["email"]), var_res_email=np.var(residuals["res_email"]))
print(model_treatment.summary())

plt.scatter(residuals["res_email"], residuals["res_payments"], s=5)
grid = np.linspace(-0.7, 1)
plt.plot(grid, model_treatment.params["Intercept"] + grid * model_treatment.params["res_email"], c="C1")
plt.xlabel("Email Residuals")
plt.ylabel("Payments Residuals")
plt.show()

# %%
ex7_3 = sp.regress("payments ~ email + credit_limit + risk_score", data=data)
print(ex7_3.summary())

# %% [markdown]
# ## Mostly harmful controls
#
# ```stata
# regress days treatment
# regress days treatment if hospital == 0
# regress days treatment if hospital == 1
# regress days treatment severity
# regress days treatment severity hospital
# ```

# %%
hospital = read("hospital_treatment.csv")
ex7_4 = sp.regress("days ~ treatment", data=hospital)
ex7_5 = sp.regress("days ~ treatment", data=hospital.query("hospital==0"))
ex7_6 = sp.regress("days ~ treatment", data=hospital.query("hospital==1"))
ex7_7 = sp.regress("days ~ treatment + severity", data=hospital)
ex7_8 = sp.regress("days ~ treatment + severity + hospital", data=hospital)
print(sp.regtable(ex7_4, ex7_5, ex7_6, ex7_7, ex7_8))

# %% [markdown]
# Controlling for the hospital takes away most of the variation in the
# treatment: the residual regression has the same slope with a large
# standard error. The book's hand-computed standard error divides by n − 2;
# the long regression's by n − 4.

# %%
model_treatment = sp.regress("treatment ~ severity + hospital", data=hospital)
model_days = sp.regress("days ~ severity + hospital", data=hospital)
residuals = pd.DataFrame(dict(res_days=hospital["days"] - model_days.fitted_values(),
                              res_treatment=hospital["treatment"] - model_treatment.fitted_values()))
model_treatment = sp.regress("res_days ~ res_treatment", data=residuals)
print(model_treatment.summary())
ex7_9 = slope(model_treatment, "res_treatment")
print("Treatment Variance", np.var(hospital["treatment"]))
print("Treatment Residual Variance", np.var(residuals["res_treatment"]))

resid = residuals["res_days"] - model_treatment.fitted_values()
sigma_hat = sum(resid ** 2) / (len(resid) - 2)
var = sigma_hat / sum((residuals["res_treatment"] - residuals["res_treatment"].mean()) ** 2)
print("SE of the Coeficient:", np.sqrt(var))
ex7_9_var = scalars(var_treatment=np.var(hospital["treatment"]),
                    var_res_treatment=np.var(residuals["res_treatment"]), se_by_hand=np.sqrt(var))

# %% [markdown]
# ## Bad controls: selection bias
#
# Opening the email and entering a payment agreement are caused by the
# email itself. Controlling for them biases the effect.
#
# ```stata
# regress payments email credit_limit risk_score
# regress payments email credit_limit risk_score opened agreement
# ```

# %%
ex7_10 = sp.regress("payments ~ email + credit_limit + risk_score", data=data)
ex7_11 = sp.regress("payments ~ email + credit_limit + risk_score + opened + agreement", data=data)
print(sp.regtable(ex7_10, ex7_11))
