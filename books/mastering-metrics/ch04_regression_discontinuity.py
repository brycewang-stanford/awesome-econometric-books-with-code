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
# # Chapter 4 — Regression Discontinuity Designs
#
# Joshua Angrist and Jörn-Steffen Pischke, *Mastering 'Metrics* (2014),
# Chapter 4, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
# from the book's official Stata code. The do-file
# [`stata/ch04.do`](stata/ch04.do) runs that code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# The data are Carpenter and Dobkin's (2009) death rates per 100,000 by age
# in months around the 21st birthday, the US minimum legal drinking age (MLDA).
# The book's RD regressions are ordinary least squares on these 48 age cells.
#
# Original code for this chapter:
# [`master_cd_rd.do`](original/Chapter-4-Table-4-1-Fig-4-2-4-4-4-5/master_cd_rd.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp
from mm_data import read_data

# %% [markdown]
# ## Figures 4.2 and 4.4 — Linear and quadratic fits at the MLDA cutoff
#
# Stata (`master_cd_rd.do`):
# ```stata
# gen age = agecell - 21
# gen over21 = agecell >= 21
# gen age2 = age^2
# gen over_age = over21*age
# gen over_age2 = over21*age2
# reg all age over21
# reg all age over21 over_age
# reg all age age2 over21
# reg all age age2 over21 over_age over_age2
# ```
# Two of the 50 cells have no death rates; `regress` drops them, and so does
# StatsPAI.

# %%
mlda = read_data("AEJfigs.dta")
mlda["age"] = mlda.agecell - 21
mlda["over21"] = (mlda.agecell >= 21).astype(int)
mlda["age2"] = mlda.age ** 2
mlda["over_age"] = mlda.over21 * mlda.age
mlda["over_age2"] = mlda.over21 * mlda.age2

ex4_2_lin = sp.regress("all ~ age + over21", data=mlda)
ex4_2_lin_inter = sp.regress("all ~ age + over21 + over_age", data=mlda)
ex4_4_quad = sp.regress("all ~ age + age2 + over21", data=mlda)
ex4_4_quad_inter = sp.regress("all ~ age + age2 + over21 + over_age + over_age2", data=mlda)
print(sp.regtable(ex4_2_lin, ex4_2_lin_inter, ex4_4_quad, ex4_4_quad_inter,
                  model_labels=["linear", "linear × side", "quadratic", "quadratic × side"]))

# %%
cells = mlda.dropna(subset=["all"])
fit = pd.Series(ex4_2_lin.predict(cells), index=cells.index)
fitq = pd.Series(ex4_4_quad_inter.predict(cells), index=cells.index)
plt.scatter(cells.agecell, cells["all"], s=12, color="black")
for side in (cells.age < 0, cells.age >= 0):
    plt.plot(cells.agecell[side], fit[side], color="black")
    plt.plot(cells.agecell[side], fitq[side], color="red", ls="--")
plt.axvline(21, color="gray", lw=0.5)
plt.xlabel("Age")
plt.ylabel("Mortality rate from all causes (per 100,000)")
plt.title("Figures 4.2 and 4.4")
plt.show()

# %% [markdown]
# Deaths jump by about 7.7 per 100,000 at age 21 under the linear fit.
#
# ## Figure 4.5 — Motor vehicle accidents and internal causes
#
# ```stata
# reg mva age over21
# reg mva age age2 over21 over_age over_age2
# reg internal age over21
# reg internal age age2 over21 over_age over_age2
# ```

# %%
quad = "age + age2 + over21 + over_age + over_age2"
ex4_5_mva_lin = sp.regress("mva ~ age + over21", data=mlda)
ex4_5_mva_quad = sp.regress(f"mva ~ {quad}", data=mlda)
ex4_5_internal_lin = sp.regress("internal ~ age + over21", data=mlda)
ex4_5_internal_quad = sp.regress(f"internal ~ {quad}", data=mlda)

for var, model, label in [("mva", ex4_5_mva_quad, "Motor vehicle fatalities"),
                          ("internal", ex4_5_internal_quad, "Deaths from internal causes")]:
    plt.scatter(cells.agecell, cells[var], s=12)
    f = pd.Series(model.predict(cells), index=cells.index)
    for side in (cells.agecell < 21, cells.agecell >= 21):
        plt.plot(cells.agecell[side], f[side], color="black")
    plt.text(20.1 if var == "mva" else 22, 28 if var == "mva" else 17, label)
plt.xlabel("Age")
plt.ylabel("Mortality rate (per 100,000)")
plt.title("Figure 4.5")
plt.show()

# %% [markdown]
# Motor vehicle deaths jump at 21; deaths from internal causes, which alcohol
# should not affect quickly, do not.
#
# ## Table 4.1 — Sharp RD estimates of MLDA effects on mortality
#
# Four specifications for each cause of death, with robust standard errors:
# ```stata
# gen ext_oth = external - homicide - suicide - mva
# reg `x' age over21, robust
# reg `x' age age2 over21 over_age over_age2, robust
# reg `x' age over21 if agecell >= 20 & agecell <= 22, robust
# reg `x' age age2 over21 over_age over_age2 if agecell >= 20 & agecell <= 22, robust
# ```

# %%
mlda["ext_oth"] = mlda.external - mlda.homicide - mlda.suicide - mlda.mva
window = mlda[(mlda.agecell >= 20) & (mlda.agecell <= 22)]
table41 = {}
for x in ["all", "mva", "suicide", "homicide", "ext_oth", "internal", "alcohol"]:
    specs = [sp.regress(f"{x} ~ age + over21", data=mlda, robust="hc1"),
             sp.regress(f"{x} ~ {quad}", data=mlda, robust="hc1"),
             sp.regress(f"{x} ~ age + over21", data=window, robust="hc1"),
             sp.regress(f"{x} ~ {quad}", data=window, robust="hc1")]
    for k, model in enumerate(specs, start=1):
        globals()[f"ex4_1_{x}_{k}"] = model
    table41[x] = [f"{m.params['over21']:.2f} ({m.std_errors['over21']:.2f})" for m in specs]

print(pd.DataFrame(table41, index=["ages 19–22, linear", "ages 19–22, quadratic",
                                   "ages 20–21, linear", "ages 20–21, quadratic"]).T)

# %% [markdown]
# The jump in deaths at 21 comes from motor vehicle accidents, suicides and
# alcohol, while internal causes barely move.
