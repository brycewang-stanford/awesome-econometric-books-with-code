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
# # Chapter 14 — Panel Data and Fixed Effects
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 14](https://matheusfacure.github.io/python-causality-handbook/14-Panel-Data-and-Fixed-Effects.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch14.do`](stata/ch14.do).
#
# The `wage_panel` data of `linearmodels` (Vella and Verbeek, 545 men
# observed 1980–1987). The book's `PanelOLS` becomes `sp.panel` (entity
# fixed effects, Stata `xtreg, fe`) and `sp.feols` (entity and year fixed
# effects, Stata `reghdfe`).
#
# **Standard errors differ from the book's.** `PanelOLS(...).fit(cov_type=
# "clustered")` applies no small-sample factor; Stata's `xtreg, fe
# vce(cluster)` and `reghdfe` apply G/(G − 1) (and (n − 1)/(n − k)), and so
# does StatsPAI. The coefficients are the book's.
#
# Original code for this chapter:
# [`14-Panel-Data-and-Fixed-Effects.ipynb`](original/causal-inference-for-the-brave-and-true/14-Panel-Data-and-Fixed-Effects.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import read
from fbfit import Fit

# %%
data = read("wage_panel.csv")
print(data.head())

# %% [markdown]
# Wages rise over the years.
#
# ```stata
# regress lwage i.year
# ```

# %%
ex14_1 = sp.regress("lwage ~ C(year)", data=data)
print(ex14_1.summary())
print(data.groupby("year")["lwage"].mean())
# variables that never change within a person have zero within-person std
print(data.groupby("nr").std().sum())

# %% [markdown]
# ## Fixed effects by demeaning
#
# Subtract each person's mean and run OLS on the deviations. The intercept
# of that regression is zero by construction (1e-17), so only the slopes are
# compared; the OLS standard errors ignore the 545 means that were
# subtracted.
#
# ```stata
# foreach v in lwage married expersq union hours {
#     egen m_`v' = mean(`v'), by(nr)
#     gen d_`v' = `v' - m_`v'
# }
# regress d_lwage d_married d_expersq d_union d_hours
# ```

# %%
Y, T = "lwage", "married"
X = [T, "expersq", "union", "hours"]
mean_data = data.groupby("nr")[X + [Y]].mean()
demeaned_data = data.set_index("nr")[X + [Y]] - mean_data
demeaned = sp.regress(f"{Y} ~ {'+'.join(X)}", data=demeaned_data)
print(demeaned.summary())
ex14_2 = Fit(demeaned.params.drop("Intercept"), demeaned.std_errors.drop("Intercept"), int(demeaned.nobs))

# %% [markdown]
# The same coefficients from `sp.panel`, with standard errors clustered by
# person.
#
# ```stata
# xtset nr year
# xtreg lwage expersq union married hours, fe vce(cluster nr)
# ```

# %%
ex14_3 = sp.panel(data, "lwage ~ expersq + union + married + hours", entity="nr", time="year",
                  method="fe", cluster="nr")
print(ex14_3.summary())

# %% [markdown]
# Time-invariant variables cannot be estimated with person fixed effects;
# pooled OLS can, but is biased by ability.
#
# ```stata
# regress lwage expersq union married hours black hisp educ
# ```

# %%
ex14_4 = sp.regress("lwage ~ expersq + union + married + hours + black + hisp + educ", data=data)
print(ex14_4.summary())

# %% [markdown]
# ## Visualizing fixed effects
#
# ```stata
# regress purchase mkt_costs
# regress purchase mkt_costs i.city
# ```

# %%
toy_panel = pd.DataFrame({
    "mkt_costs": [5, 4, 3.5, 3, 10, 9.5, 9, 8, 4, 3, 2, 1, 8, 7, 6, 4],
    "purchase": [12, 9, 7.5, 7, 9, 7, 6.5, 5, 15, 14.5, 14, 13, 11, 9.5, 8, 5],
    "city": ["C0", "C0", "C0", "C0", "C2", "C2", "C2", "C2", "C1", "C1", "C1", "C1", "C3", "C3", "C3", "C3"],
})
ex14_5 = sp.regress("purchase ~ mkt_costs", data=toy_panel)
ex14_6 = sp.regress("purchase ~ mkt_costs + C(city)", data=toy_panel)
print(sp.regtable(ex14_5, ex14_6))

fe_toy = toy_panel.assign(y_hat=np.asarray(ex14_6.fitted_values()))
plt.scatter(toy_panel.mkt_costs, toy_panel.purchase)
for city in fe_toy["city"].unique():
    plot_df = fe_toy.query(f"city=='{city}'")
    plt.plot(plot_df.mkt_costs, plot_df.y_hat, c="C2")
plt.plot(toy_panel.mkt_costs, np.asarray(ex14_5.fitted_values()), c="C1", label="Regression Line")
plt.title("Fixed Effect Model")
plt.xlabel("Marketing Costs (in 1000)")
plt.ylabel("In-app Purchase (in 1000)")
plt.legend()
plt.show()

# %% [markdown]
# ## Time effects
#
# Person and year fixed effects, standard errors clustered by person and by
# year (two-way).
#
# ```stata
# reghdfe lwage expersq union married hours, absorb(nr year) vce(cluster nr year)
# ```

# %%
ex14_7 = sp.feols("lwage ~ expersq + union + married + hours | nr + year", data,
                  vcov={"CL": "nr+year"})
print(ex14_7.summary())
