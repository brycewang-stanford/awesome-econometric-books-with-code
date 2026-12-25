# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 13 — Counts
#
# Rabe-Hesketh & Skrondal (2022), Chapter 13, with StatsPAI: the number of
# doctor visits before and after the 1997 German health reform
# (`drvisits.dta`, two observations per woman). Poisson regression with
# cluster-robust standard errors, the random-intercept Poisson model by
# 12-point adaptive quadrature, a random coefficient for the reform,
# negative binomial models (NB2 and NB1), quasi-Poisson, the
# random-intercept negative binomial, fixed-effects Poisson and GEE.
# Stata reference run: [`stata/ch13.do`](stata/ch13.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `poisson ..., vce(cluster id)` | `sp.poisson(..., cluster="id")` |
# | `xtpoisson ..., normal` / `mepoisson ..., intpoints(12)` | `sp.mepoisson(df, y, X, "id", nAGQ=12, intmethod="mvaghermite")` |
# | `mepoisson ... \|\| id: reform, cov(un) intmethod(laplace)` | `sp.mepoisson(..., x_random=["reform"])` |
# | `nbreg ..., dispersion(mean)` / `(constant)` | `sp.nbreg(..., dispersion="mean")` / `"constant"` |
# | `glm ..., family(poisson) scale(x2)` | `sp.glm(..., family="poisson", scale="x2")` |
# | `menbreg ... \|\| id:` | `sp.menbreg(df, y, X, "id", nAGQ=7)` |
# | `xtpoisson ..., fe` | `sp.poisson("y ~ X + C(id)")` (the book's `poisson ... i.id`) |
# | `xtgee ..., family(poisson) vce(robust)` | `sp.gee(..., family="poisson", corstr="exchangeable")` |
#
# The random-coefficient model (and the random-intercept model it is
# tested against) is fitted by the Laplace approximation on both sides; the
# book uses Stata's default 7-point quadrature there. StatsPAI takes
# adaptive quadrature with random slopes too, but that fit is not compared
# yet. Not ported: `mepoisson, vce(robust)` (`sp.mepoisson` has no
# sandwich estimator), the `gllamm` fits, the simulation
# of 13.10 and the nonparametric maximum likelihood (`gllamm, ip(f)`) of the
# lip-cancer data in 13.11.
#
# Original code for this chapter: [`ch13.do`](original/ch13.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

import rh_data
from rhfit import fx, mevar, scalars

df = rh_data.load("drvisits").astype(float)
X = ["reform", "age", "educ", "married", "badh", "loginc", "summer"]
f = "numvisit ~ " + " + ".join(X)

# %% [markdown]
# ## 13.4–13.5 Poisson and random-intercept Poisson

# %%
sec13_4_poisson_cluster = fx(sp.poisson(f, data=df, cluster="id"), X)
m = sp.mepoisson(df, "numvisit", X, "id", nAGQ=12, intmethod="mvaghermite")  # Stata's quadrature rule
print(m.summary())
sec13_5_xtpoisson = fx(m, X)
sec13_5_xtpoisson_ll = scalars(ll=m.log_likelihood)
sec13_5_mepoisson = fx(m, X)
sec13_5_mepoisson_var = mevar(m)

# %% [markdown]
# ## 13.6 Random coefficient of the reform (Laplace)

# %%
ri = sp.mepoisson(df, "numvisit", X, "id")
sec13_6_ri_laplace_ll = scalars(ll=ri.log_likelihood)
rc = sp.mepoisson(df, "numvisit", X, "id", x_random=["reform"])
print(rc.summary())
sec13_6_rc = fx(rc, X)
sec13_6_rc_ll = scalars(ll=rc.log_likelihood)
sec13_6_lrtest = scalars(chi2=sp.lrtest(ri, rc).chi2)

# %% [markdown]
# ## 13.7 Overdispersion

# %%
fit = sp.nbreg(f, data=df, dispersion="mean")
print(fit.summary())
sec13_7_nb2 = fx(fit, X)
sec13_7_nb2_alpha = scalars(nb_alpha=fit.model_info["dispersion"])
sec13_7_nb1 = fx(sp.nbreg(f, data=df, dispersion="constant"), X)
sec13_7_glm_x2 = fx(sp.glm(f, data=df, family="poisson", scale="x2"), X)
m = sp.menbreg(df, "numvisit", X, "id", nAGQ=7)
print(m.summary())
sec13_7_menbreg = fx(m, X)
sec13_7_menbreg_ll = scalars(ll=m.log_likelihood)

# %% [markdown]
# ## 13.8–13.9 Fixed effects and GEE
#
# Age is dropped from the fixed-effects model: it rises by the same half
# year for every woman and is collinear with the reform dummy within women.

# %%
XF = [x for x in X if x != "age"]
# xtpoisson, fe is conditional ML; Poisson with a dummy per woman gives the
# same estimates and standard errors (the book shows this). Women with two
# zero counts or one observation carry no information and are dropped, as
# Stata does. (sp.fepois(..., vcov="iid") gives the same estimates but
# multiplies the variance by (N-1)/(N-K) counting the absorbed effects.)
g = df.groupby("id")["numvisit"]
fe = df[(g.transform("sum") > 0) & (g.transform("count") > 1)]
fit = sp.poisson("numvisit ~ " + " + ".join(XF) + " + C(id)", data=fe)
sec13_8_xtpoisson_fe = fx(fit, XF)
fit = sp.gee(f, df, id="id", family="poisson", corstr="exchangeable", tol=1e-12, maxiter=1000,
             dof_correction=False,
             ssc="stata")
sec13_9_gee = fx(fit, X)

# %%
_RULE = ("intmethod='mvaghermite', the quadrature rule of Stata's mepoisson; with the default rule the standard error of the "
         "variance is 1.8e-4 (relative) away. Stata run with tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12), which "
         "moves nothing by more than 1e-7")
PARITY_NOTES = {"sec13_5_mepoisson": _RULE, "sec13_5_mepoisson_var": _RULE}
