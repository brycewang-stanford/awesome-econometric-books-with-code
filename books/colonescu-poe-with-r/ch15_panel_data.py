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
# # Chapter 15 — Panel Data Models
#
# Colonescu, *Principles of Econometrics with R*, Chapter 15, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch15.do`](stata/ch15.do).
#
# | R (`plm`, `lmtest`, `systemfit`) | StatsPAI | Stata |
# |---|---|---|
# | `plm(..., model="pooling")` | `sp.regress` / `sp.panel(method="pooled")` | `regress` |
# | `vcovHC(type="HC0", cluster="group")` | `sp.regress(cluster="id")` rescaled (see 15.2) | `regress, vce(cluster id)` rescaled |
# | `plm(..., model="within")` | `sp.panel(method="fe")` | `xtreg, fe` |
# | `pFtest(within, pooled)` | residual sums of squares | `areg` and `regress` |
# | `plmtest(pooled)` (Honda) | `sqrt` of `PanelResults.bp_lm_test()` | `sqrt` of `xttest0` |
# | `plm(..., model="random", random.method="swar")` | `sp.panel(method="re")` | `xtreg, re` |
# | `phtest(within, random)` | `sp.hausman(fe, re)` | `hausman fe re` |
# | `plm(..., model="ht")` | `sp.xthtaylor(..., endog=[...])` | `xthtaylor, endog()` |
# | `pooltest(pooled, pvcm)` | `sp.chow_test` | Chow F from `regress` |
# | `gqtest(..., order.by=firm)` | two `sp.regress` fits | two `regress` fits |
# | `systemfit(method="SUR")` | `sp.sureg` | `sureg` |
#
# `I(exper^2)` and `I(tenure^2)` are the dataset's `exper2` and `tenure2`.
#
# Original code for this chapter:
# [`ch15_panel-data-models.R`](original/ch15_panel-data-models.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from rp_data import read_data
from rpfit import Fit, scalars

nls = read_data("nls_panel")
nls["id"] = nls.id.astype(int)
nls["year"] = nls.year.astype(int)
assert np.allclose(nls.exper2, nls.exper ** 2) and np.allclose(nls.tenure2, nls.tenure ** 2)

# %% [markdown]
# ## 15.1 Organizing the data as a panel
#
# `pdim(nlspd)`: 716 individuals observed in 5 years, a balanced panel.

# %%
sec15_1_pdim = scalars(n=nls.id.nunique(), T=nls.year.nunique(), N=len(nls))
print(nls[nls.id.isin([1, 2])][["id", "year", "lwage", "hours", "age", "educ", "exper", "tenure"]])
print(sec15_1_pdim.params)

# %% [markdown]
# ## 15.2 The pooled model
#
# `plm(model="pooling")` is OLS. The book's cluster-robust standard errors,
# `vcovHC(type="HC0", cluster="group")`, are the sandwich with no
# small-sample factor. StatsPAI's clustered variance (and Stata's) carries
# `G/(G-1) · (N-1)/(N-K)`, so both are multiplied by
# `sqrt((G-1)/G · (N-K)/(N-1))` to reach the book's numbers.

# %%
WAGE = "lwage ~ educ + exper + exper2 + tenure + tenure2 + black + south + union"
sec15_2_pooled = sp.regress(WAGE, data=nls)
cl = sp.regress(WAGE, data=nls, cluster="id")
G, N, K = nls.id.nunique(), len(nls), len(cl.params)
sec15_2_pooled_cr0 = Fit(cl.params, cl.std_errors * np.sqrt((G - 1) / G * (N - K) / (N - 1)), N)
print(pd.DataFrame({"b": sec15_2_pooled.params, "se": sec15_2_pooled.std_errors,
                    "se_CR0": sec15_2_pooled_cr0.std_errors}))

# %% [markdown]
# ## 15.3 The fixed effects model
#
# The least-squares dummy-variable model on the first ten individuals,
# `lm(lwage ~ ... + factor(id) - 1)`; StatsPAI lists the ten dummies first.

# %%
nls10 = nls[nls.id <= 10].copy()
sec15_3_lsdv10 = sp.regress("lwage ~ C(id) + exper + exper2 + tenure + tenure2 + union - 1", data=nls10)
print(sec15_3_lsdv10.summary())

# %% [markdown]
# The within estimator on the full sample and on the ten individuals.

# %%
FE = "lwage ~ exper + exper2 + tenure + tenure2 + south + union"
sec15_3_within = sp.panel(nls, FE, entity="id", time="year", method="fe")
sec15_3_within10 = sp.panel(nls10, "lwage ~ exper + exper2 + tenure + tenure2 + union",
                            entity="id", time="year", method="fe")
print(sec15_3_within.summary())

# %% [markdown]
# `pFtest(wage.within, wage.pooled)` compares the within model with the
# book's pooled model, which also has `educ` and `black`: the F statistic
# from the two residual sums of squares, with `713` and `2858` degrees of
# freedom. StatsPAI's own `f_test_effects()` is Stata's `F test that all
# u_i=0` (the pooled model with the within model's regressors), with
# `715` numerator degrees of freedom.

# %%
lsdv = sp.regress("lwage ~ exper + exper2 + tenure + tenure2 + south + union + C(id)", data=nls)
ssr_fe = float(np.sum(np.asarray(lsdv.residuals()) ** 2))
ssr_po = float(np.sum(np.asarray(sec15_2_pooled.residuals()) ** 2))
df_fe = N - len(lsdv.params)
df_po = N - len(sec15_2_pooled.params)
F = ((ssr_po - ssr_fe) / (df_po - df_fe)) / (ssr_fe / df_fe)
sec15_3_pftest = scalars(F=F, df1=df_po - df_fe, df2=df_fe, p=stats.f.sf(F, df_po - df_fe, df_fe))
sec15_3_ftest_ui = sec15_3_within.f_test_effects()
print(sec15_3_pftest.params, sec15_3_ftest_ui["statistic"], sec15_3_ftest_ui["df1"])

# %% [markdown]
# ## 15.4 The random effects model
#
# `plmtest(wage.pooled, effect="individual")` is Honda's test, the square
# root of the Breusch–Pagan LM statistic (`xttest0`).

# %%
pooled_panel = sp.panel(nls, WAGE, entity="id", time="year", method="pooled")
bp = pooled_panel.bp_lm_test()
sec15_4_plmtest = scalars(honda=np.sqrt(bp["statistic"]), LM=bp["statistic"])
print(sec15_4_plmtest.params)

# %% [markdown]
# The Swamy–Arora random effects model, its variance components, and the
# Hausman test of the within against the random effects estimates (on the
# six coefficients they share).

# %%
sec15_4_random = sp.panel(nls, WAGE, entity="id", time="year", method="re")
mi = sec15_4_random.model_info
sec15_4_random_comp = scalars(sigma_u=mi["sigma_u"], sigma_e=mi["sigma_e"], theta=mi["theta"])
sec15_4_hausman = sp.hausman(sec15_3_within, sec15_4_random)
print(sec15_4_random.summary())
print(sec15_4_random_comp.params, sec15_4_hausman["statistic"], sec15_4_hausman["pvalue"])

# %% [markdown]
# The Hausman–Taylor estimator, with `educ` (time-invariant) and `south`
# (time-varying) endogenous. StatsPAI and Stata list the time-varying
# exogenous, time-varying endogenous, time-invariant exogenous and
# time-invariant endogenous regressors in that order.

# %%
sec15_4_ht = sp.xthtaylor(WAGE, nls, id="id", time="year", endog=["educ", "south"])
print(pd.DataFrame({"b": sec15_4_ht.params, "se": sec15_4_ht.std_errors}))

# %% [markdown]
# ## 15.5 Grunfeld's investment example
#
# General Electric (`firm = 1`) and Westinghouse (`firm = 2`), 1935–1954.
# The pooled model and its error variance.

# %%
grun = read_data("grunfeld2")
grun["firm"] = grun.firm.astype(int)
grun["year"] = grun.year.astype(int)
grun = grun.sort_values(["firm", "year"]).reset_index(drop=True)
sec15_5_pool = sp.regress("inv ~ v + k", data=grun)
sse_pool = float(np.sum(np.asarray(sec15_5_pool.residuals()) ** 2))
sec15_5_pool_sig2 = scalars(SSE=sse_pool, sigma2=sse_pool / (len(grun) - 3))

# %% [markdown]
# `inv ~ v*firm + k*firm`: every coefficient differs between the firms.
# The interactions are built as columns, in R's term order.

# %%
grun["d2"] = (grun.firm == 2).astype(float)
grun["vd2"], grun["kd2"] = grun.v * grun.d2, grun.k * grun.d2
sec15_5_fe = sp.regress("inv ~ v + d2 + k + vd2 + kd2", data=grun)
sse_fe = float(np.sum(np.asarray(sec15_5_fe.residuals()) ** 2))
sec15_5_fe_sig2 = scalars(SSE=sse_fe, sigma2=sse_fe / (len(grun) - 6))
print(sec15_5_fe.summary())

# %% [markdown]
# `pvcm(model="within")` is OLS firm by firm (the book's `grun1.pool` and
# `grun2.pool`); `pooltest` is the Chow test that the two firms share their
# coefficients.

# %%
sec15_5_firm1 = sp.regress("inv ~ v + k", data=grun[grun.firm == 1])
sec15_5_firm2 = sp.regress("inv ~ v + k", data=grun[grun.firm == 2])
sse1 = float(np.sum(np.asarray(sec15_5_firm1.residuals()) ** 2))
sse2 = float(np.sum(np.asarray(sec15_5_firm2.residuals()) ** 2))
sec15_5_firm_sig2 = scalars(sig2_1=sse1 / 17, sig2_2=sse2 / 17)
chow = sp.chow_test(grun, "inv", ["v", "k"], break_point=20)
sec15_5_pooltest = scalars(F=chow["statistic"], p=chow["pvalue"])
print(sec15_5_firm_sig2.params, sec15_5_pooltest.params)

# %% [markdown]
# `gqtest(grun.pool, point=0.5, alternative="two.sided", order.by=firm)`:
# the Goldfeld–Quandt ratio of the second firm's error variance to the
# first's, with a two-sided p-value. StatsPAI has no Goldfeld–Quandt
# function, so the ratio comes from the two firm regressions.

# %%
gq = (sse2 / 17) / (sse1 / 17)
sec15_5_gqtest = scalars(GQ=gq, p=2 * min(stats.f.cdf(gq, 17, 17), stats.f.sf(gq, 17, 17)))
print(sec15_5_gqtest.params)

# %% [markdown]
# Seemingly unrelated regressions of the two firms' investment equations.
# `systemfit` divides the residual cross-products by
# `sqrt((T - k_i)(T - k_j))` (Stata's `sureg, dfk`), `sp.sureg` by `T`
# (Stata's default `sureg`), so the book's standard errors are those below
# times `sqrt(20/17)`; the coefficients are the same, because with equal
# `k_i` the two covariance matrices differ by a constant.

# %%
wide = grun.pivot(index="year", columns="firm", values=["inv", "v", "k"])
wide.columns = [f"{a}{b}" for a, b in wide.columns]
wide = wide.reset_index()
sur = sp.sureg({"GE": ("inv1", ["v1", "k1"]), "WE": ("inv2", ["v2", "k2"])}, wide)
order = ["GE:v1", "GE:k1", "GE:_cons", "WE:v2", "WE:k2", "WE:_cons"]
names = ["inv1_v1", "inv1_k1", "inv1_cons", "inv2_v2", "inv2_k2", "inv2_cons"]
sec15_5_sur = Fit(pd.Series(sur.params[order].to_numpy(), index=names),
                  pd.Series(sur.std_errors[order].to_numpy(), index=names))
print(pd.DataFrame({"b": sur.params, "se": sur.std_errors, "se_systemfit": sur.std_errors * np.sqrt(20 / 17)}))
