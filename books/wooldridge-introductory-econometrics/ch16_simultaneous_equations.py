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
# # Chapter 16 — Simultaneous Equations Models
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 16,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch16.do`](stata/ch16.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Each structural equation of a simultaneous equations model (SEM) is
# estimated by 2SLS. The exogenous variables excluded from that equation, but
# appearing elsewhere in the system, are its instruments. `sp.three_sls`
# estimates the whole system at once.
#
# Original code for this chapter:
# [`../heiss-using-python-intro-econometrics/original/16/`](../heiss-using-python-intro-econometrics/original/16/)
# ([sources and licence](original/README.md)).

# %%
from types import SimpleNamespace

import statspai as sp
import wooldridge as woo

# %% [markdown]
# ## Example 16.5 — Labor supply of married, working women
#
# Labor supply (hours) and wage offer equations:
#
# $$hours = \alpha_1 \log(wage) + \beta_{10} + \beta_{11} educ + \beta_{12} age + \beta_{13} kidslt6 + \beta_{14} nwifeinc + u_1$$
# $$\log(wage) = \alpha_2 hours + \beta_{20} + \beta_{21} educ + \beta_{22} exper + \beta_{23} exper^2 + u_2$$
#
# `exper` and `expersq` identify the supply equation; `age`, `kidslt6` and
# `nwifeinc` identify the wage offer equation.
#
# Stata: `ivregress 2sls hours educ age kidslt6 nwifeinc (lwage = exper expersq), small`

# %%
mroz = woo.data("mroz")
mroz = mroz[mroz["lwage"].notna()].copy()   # women in the labor force

ex16_5_hours = sp.ivreg(
    "hours ~ educ + age + kidslt6 + nwifeinc + (lwage ~ exper + expersq)", data=mroz
)
print(ex16_5_hours.summary())

# %% [markdown]
# The labor supply curve slopes upward: a 1% higher wage raises annual hours by
# about $1{,}640/100 \approx 16.4$. OLS, which ignores simultaneity, gives a
# negative and insignificant wage effect.
#
# StatsPAI's summary also flags that `exper` and `expersq` are only moderately
# strong instruments here (effective first-stage F ≈ 9.3, below the
# Montiel Olea–Pflueger 10% critical value), so the 2SLS interval is optimistic.
#
# Stata: `regress hours educ age kidslt6 nwifeinc lwage`

# %%
ex16_5_hours_ols = sp.regress("hours ~ educ + age + kidslt6 + nwifeinc + lwage", data=mroz)
print(f"OLS  lwage: {ex16_5_hours_ols.params['lwage']:9.2f}")
print(f"2SLS lwage: {ex16_5_hours.params['lwage']:9.2f}")

# %% [markdown]
# The wage offer equation, with hours instrumented by the variables excluded from it:
#
# Stata: `ivregress 2sls lwage educ exper expersq (hours = age kidslt6 nwifeinc), small`

# %%
ex16_5_wage = sp.ivreg(
    "lwage ~ educ + exper + expersq + (hours ~ age + kidslt6 + nwifeinc)", data=mroz
)
print(ex16_5_wage.summary())

# %% [markdown]
# Hours have no detectable effect on the wage offer, and the return to
# education (about 11%) is close to the OLS estimate. The instruments for
# `hours` are weak (effective F ≈ 4.5), which the summary reports.
#
# ### Section 16.5 — Estimating the whole system by 3SLS
#
# Three-stage least squares uses the correlation between the two errors.
#
# Stata: `reg3 (hours educ age kidslt6 nwifeinc lwage) (lwage educ exper expersq hours)`

# %%
system_3sls = sp.three_sls(
    equations={
        "hours": ("hours", ["educ", "age", "kidslt6", "nwifeinc"], ["lwage"]),
        "lwage": ("lwage", ["educ", "exper", "expersq"], ["hours"]),
    },
    data=mroz,
    instruments=["educ", "age", "kidslt6", "nwifeinc", "exper", "expersq"],
)
print(system_3sls.summary())

# %% [markdown]
# For the parity check, each equation is wrapped as a coefficient table.
# The system result keeps them in `.equations`.

# %%
def equation(system, name):
    eq = system.equations[name]
    return SimpleNamespace(params=eq["params"], std_errors=eq["se"], nobs=system.n_obs)


ex16_5_3sls_hours = equation(system_3sls, "hours")
ex16_5_3sls_wage = equation(system_3sls, "lwage")

# %% [markdown]
# ## Example 16.6 — Inflation and openness
#
# Romer (1993): more open economies should have lower inflation. Openness
# (imports as a share of GDP) is endogenous; land area (`lland`) is the
# instrument, since smaller countries trade more.
#
# Stata: `regress open lpcinc lland`, `ivregress 2sls inf lpcinc (open = lland), small`

# %%
openness = woo.data("openness")
ex16_6_fs = sp.regress("open ~ lpcinc + lland", data=openness)
print(ex16_6_fs.summary())

ex16_6 = sp.ivreg("inf ~ lpcinc + (open ~ lland)", data=openness)
print(ex16_6.summary())

# %% [markdown]
# The first stage is strong (t on `lland` about −9.3). One
# more percentage point of openness lowers inflation by about a third of a
# point.
#
# ## Example 16.7 — Testing the permanent income hypothesis
#
# Campbell and Mankiw (1990): under the pure permanent income hypothesis,
# consumption growth `gc` is unpredictable, so the growth of disposable income
# `gy` and the real interest rate `r3` should not explain it. Both are
# endogenous; their lags, and lagged consumption growth, are the instruments
# (annual US data, 1959–1995).
#
# Stata:
# ```stata
# tsset year
# ivregress 2sls gc (gy r3 = L.gc L.gy L.r3), small
# test gy r3
# ```

# %%
consump = woo.data("consump")      # gc_1, gy_1, r3_1 are the first lags
ex16_7 = sp.ivreg("gc ~ (gy + r3 ~ gc_1 + gy_1 + r3_1)", data=consump)
print(ex16_7.summary())
ex16_7_ftest = sp.test(ex16_7, ["gy = 0", "r3 = 0"])
print(f"H0: gy and r3 do not matter, F = {ex16_7_ftest['statistic']:.2f}, "
      f"p = {ex16_7_ftest['pvalue']:.4f}")

# %% [markdown]
# A 1 percent rise in income growth raises consumption growth by about 0.59
# percent, strong evidence against the pure PIH; the real interest rate does
# not matter.
#
# ### Serial correlation after 2SLS (Section 15.7)
#
# Add the lagged 2SLS residual and re-estimate by 2SLS. Here $\hat u_{t-1}$ is
# an exact linear combination of the instruments ($gc_{t-1}$, $gy_{t-1}$,
# $r3_{t-1}$ and the constant), so one instrument drops out and the model
# becomes just identified. Stata notes "L.r3 omitted because of collinearity";
# StatsPAI gives the same estimates.
#
# Stata:
# ```stata
# predict uh if e(sample), residuals
# ivregress 2sls gc L.uh (gy r3 = L.gc L.gy L.r3), small
# ```

# %%
consump.loc[ex16_7.sample_index, "uh"] = ex16_7.residuals()
consump["uh_1"] = consump["uh"].shift(1)       # rows are consecutive years
ex16_7_serial = sp.ivreg("gc ~ uh_1 + (gy + r3 ~ gc_1 + gy_1 + r3_1)", data=consump)
print(f"rho = {ex16_7_serial.params['uh_1']:.3f} (se {ex16_7_serial.std_errors['uh_1']:.3f})")

# %% [markdown]
# No evidence of AR(1) serial correlation.
#
# ## Example 16.8 — Effect of prison population on violent crime rates
#
# Levitt (1996): yearly growth of violent crime on growth of the prison
# population, for 51 states over 1980–1993, in first differences with year
# dummies. Final decisions in prison-overcrowding lawsuits (`final1`,
# `final2`) instrument prison growth.
#
# Stata:
# `ivregress 2sls gcriv gpolpc gincpc cunem cblack cmetro cag0_14 cag15_17 cag18_24 cag25_34 y81-y93 (gpris = final1 final2), small`

# %%
prison = woo.data("prison")
prison_controls = (
    "gpolpc + gincpc + cunem + cblack + cmetro + cag0_14 + cag15_17 + cag18_24 + cag25_34 + "
    + " + ".join(f"y{y}" for y in range(81, 94))
)
ex16_8_fs = sp.regress(f"gpris ~ {prison_controls} + final1 + final2", data=prison)
ex16_8_ols = sp.regress(f"gcriv ~ {prison_controls} + gpris", data=prison)
ex16_8 = sp.ivreg(f"gcriv ~ {prison_controls} + (gpris ~ final1 + final2)", data=prison)

ex16_8_fstat = sp.test(ex16_8_fs, ["final1 = 0", "final2 = 0"])["statistic"]
print(f"first stage F on final1, final2: {ex16_8_fstat:.2f}")
print(f"OLS  gpris: {ex16_8_ols.params['gpris']:.3f} (se {ex16_8_ols.std_errors['gpris']:.3f})")
print(f"2SLS gpris: {ex16_8.params['gpris']:.3f} (se {ex16_8.std_errors['gpris']:.3f})")

# %% [markdown]
# 2SLS gives a much larger effect than OLS: a 10% increase in the prison
# population lowers violent crime by about 10%, against about 1.8% by OLS.

# %%
print(sp.regtable(
    ex16_5_hours_ols, ex16_5_hours, ex16_6, ex16_8_ols, ex16_8,
    model_labels=["Hours OLS", "Hours 2SLS", "Inflation 2SLS", "Crime OLS", "Crime 2SLS"],
    keep=["lwage", "open", "gpris"],
))
